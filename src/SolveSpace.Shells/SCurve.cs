using SolveSpace.Geometry;

namespace SolveSpace.Shells;

/// <summary>
/// A trim curve of a shell (surface.h, curve.cpp, boolean.cpp): the curve along which two
/// surfaces, <see cref="SurfA"/> and <see cref="SurfB"/>, meet. It is always piecewise
/// linear (<see cref="Pts"/>), and for the curves we construct, and for some exact
/// surface-surface intersections, also an exact rational Bezier.
/// </summary>
public sealed class SCurve : IHandled
{
    /// <inheritdoc/>
    public uint H { get; set; }

    /// <summary>In a Boolean C = A op B, the curves of A and B are copied into C; this is the
    /// handle of the copy.</summary>
    public uint NewH;
    /// <summary>Where the curve came from, in the result of a Boolean.</summary>
    public CurveSource Source;

    /// <summary>Whether <see cref="Exact"/> holds an exact form of the curve.</summary>
    public bool IsExact;
    /// <summary>The exact curve, if <see cref="IsExact"/>.</summary>
    public SBezier Exact = new();

    /// <summary>The piecewise linear curve, which is always present.</summary>
    public List<SCurvePt> Pts = new();

    /// <summary>The handle of the first surface the curve trims.</summary>
    public uint SurfA;
    /// <summary>The handle of the second surface the curve trims.</summary>
    public uint SurfB;

    /// <summary>A deep copy of the curve.</summary>
    public SCurve Clone() => new()
    {
        H = H, NewH = NewH, Source = Source, IsExact = IsExact, Exact = Exact.Clone(),
        Pts = new List<SCurvePt>(Pts), SurfA = SurfA, SurfB = SurfB,
    };

    /// <summary>Piecewise linearize a curve; its ends are vertices.</summary>
    /// <param name="sb">The curve.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public static List<SCurvePt> MakePwl(SBezier sb, double chordTol = 0, double maxDt = 0)
    {
        List<Vector> lv = sb.MakePwl(chordTol, maxDt);
        var l = new List<SCurvePt>(lv.Count);
        for (int i = 0; i < lv.Count; i++) l.Add(new SCurvePt(lv[i], i == 0 || i == lv.Count - 1));
        return l;
    }

    /// <summary>An exact curve, piecewise linearized with the default tolerance.</summary>
    /// <param name="sb">The curve; it is copied.</param>
    /// <param name="surfA">The handle of the first surface it trims.</param>
    /// <param name="surfB">The handle of the second surface it trims.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public static SCurve FromExact(SBezier sb, uint surfA = 0, uint surfB = 0, double maxDt = 0) => new()
    {
        IsExact = true, Exact = sb.Clone(), Pts = MakePwl(sb, 0, maxDt), SurfA = surfA, SurfB = surfB,
    };

    /// <summary>Scale, rotate, then translate; keeps the handle.</summary>
    /// <param name="a">The source curve.</param>
    /// <param name="t">The translation, applied last.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor, applied first.</param>
    public static SCurve FromTransformationOf(SCurve a, Vector t, Quaternion q, double scale)
    {
        var ret = new SCurve
        {
            H = a.H, IsExact = a.IsExact, Exact = a.Exact.TransformedBy(t, q, scale),
            SurfA = a.SurfA, SurfB = a.SurfB,
        };
        foreach (SCurvePt p in a.Pts)
        {
            ret.Pts.Add(p with { P = q.Rotate(p.P.ScaledBy(scale)).Plus(t) });
        }
        return ret;
    }

    /// <summary>The bounding box of the control points of <see cref="Exact"/>.</summary>
    /// <param name="ptMax">The maximum corner.</param>
    /// <param name="ptMin">The minimum corner.</param>
    public void GetAxisAlignedBounding(out Vector ptMax, out Vector ptMin)
    {
        ptMax = new Vector(Eps.VeryNegative, Eps.VeryNegative, Eps.VeryNegative);
        ptMin = new Vector(Eps.VeryPositive, Eps.VeryPositive, Eps.VeryPositive);
        for (int i = 0; i <= Exact.Deg; i++)
        {
            (ptMax, ptMin) = Vector.MakeMaxMin(Exact.Ctrl[i], ptMax, ptMin);
        }
    }

    /// <summary>The first surface this curve trims, in the operands of a Boolean.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <exception cref="InvalidOperationException"><see cref="Source"/> is not set.</exception>
    public ShellSurface GetSurfaceA(SShell a, SShell b) => Source switch
    {
        CurveSource.A => a.Surfaces.FindById(SurfA),
        CurveSource.B => b.Surfaces.FindById(SurfA),
        CurveSource.Intersection => a.Surfaces.FindById(SurfA),
        _ => throw new InvalidOperationException("Unexpected curve source"),
    };

    /// <summary>The second surface this curve trims, in the operands of a Boolean.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <exception cref="InvalidOperationException"><see cref="Source"/> is not set.</exception>
    public ShellSurface GetSurfaceB(SShell a, SShell b) => Source switch
    {
        CurveSource.A => a.Surfaces.FindById(SurfB),
        CurveSource.B => b.Surfaces.FindById(SurfB),
        CurveSource.Intersection => b.Surfaces.FindById(SurfB),
        _ => throw new InvalidOperationException("Unexpected curve source"),
    };

    /// <summary>
    /// Vertices of the shell that lie on this (exact) curve. The vertices are the ends of
    /// the trims, not of the curves: an exact intersection curve may extend past the real
    /// geometry, and splitting at such a phantom point would make T-junctions.
    /// </summary>
    private void FindVertsOnCurve(List<SInter> l, SShell sh)
    {
        GetAxisAlignedBounding(out Vector amax, out Vector amin);
        foreach (ShellSurface ss in sh.Surfaces)
        {
            foreach (STrimBy stb in ss.Trim)
            {
                for (int i = 0; i < 2; i++)
                {
                    Vector pt = i == 0 ? stb.Start : stb.Finish;
                    if (pt.OutsideAndNotOn(amax, amin)) continue;

                    double t = Exact.ClosestPointTo(pt, mustConverge: false);
                    double d = pt.Minus(Exact.PointAt(t)).Magnitude();
                    if (t > Eps.Length && t < 1.0 - Eps.Length && d < Eps.Length)
                    {
                        l.Add(new SInter { P = pt });
                    }
                }
            }
        }
    }

    /// <summary>
    /// A copy of this curve, with its piecewise linear segments split wherever they cross a
    /// surface of agnstA or agnstB, the split points refined to lie on the curve (and on the
    /// crossing surface). This curve lies where srfA and srfB meet.
    /// </summary>
    /// <param name="agnstA">The first shell to split against, or <see langword="null"/>.</param>
    /// <param name="agnstB">The second shell to split against, or <see langword="null"/>.</param>
    /// <param name="srfA">The first surface the curve trims.</param>
    /// <param name="srfB">The second surface the curve trims.</param>
    /// <exception cref="InvalidOperationException">The curve has no points.</exception>
    public SCurve MakeCopySplitAgainst(SShell? agnstA, SShell? agnstB, ShellSurface srfA, ShellSurface srfB)
    {
        SCurve ret = Clone();
        ret.Pts = new List<SCurvePt>();

        // First find any vertex that lies on our curve.
        var vertpts = new List<SInter>();
        if (IsExact)
        {
            if (agnstA != null) FindVertsOnCurve(vertpts, agnstA);
            if (agnstB != null) FindVertsOnCurve(vertpts, agnstB);
        }

        if (Pts.Count == 0) throw new InvalidOperationException("Cannot split an empty curve");
        SCurvePt prev = Pts[0];
        ret.Pts.Add(prev);

        for (int k = 1; k < Pts.Count; k++)
        {
            SCurvePt p = Pts[k];
            var il = new List<SInter>();

            // Find all the intersections with the two passed shells
            agnstA?.AllPointsIntersecting(prev.P, p.P, il, asSegment: true, trimmed: false, inclTangent: true);
            agnstB?.AllPointsIntersecting(prev.P, p.P, il, asSegment: true, trimmed: false, inclTangent: true);

            if (il.Count > 0)
            {
                // The intersections were found against the pwl edge, so refine them to lie
                // exactly on the original curve.
                foreach (SInter pi in il)
                {
                    ShellSurface srf = pi.Srf!;
                    if (srf == srfA || srf == srfB)
                    {
                        // The edge intersects the surfaces it trims at its endpoints; those
                        // don't count (and would make the refinement singular).
                        pi.Tag = 1;
                        continue;
                    }

                    Point2d puv = srf.S.ClosestPointTo(pi.P, mustConverge: false);

                    // Split if the intersection lies within the surface's trim, or within
                    // the chord tolerance of it; splitting unnecessarily doesn't hurt.
                    BspClass c = srf.Bsp?.ClassifyPoint(puv, default, srf.S) ?? BspClass.Outside;
                    if (c == BspClass.Outside)
                    {
                        double d = srf.Bsp?.MinimumDistanceToEdge(puv, srf.S) ?? Eps.VeryPositive;
                        if (d > Tolerances.ChordTolMm)
                        {
                            pi.Tag = 1;
                            continue;
                        }
                    }

                    // Refine to within Eps, to match the ends of different chopped curves.
                    double u = puv.X, v = puv.Y;
                    if (IsExact) srf.S.PointOnCurve(Exact, ref u, ref v);
                    else srf.S.PointOnSurfaces(srfA.S, srfB.S, ref u, ref v);
                    pi.P = srf.S.PointAt(u, v);
                }
                il.RemoveAll(pi => pi.Tag != 0);
            }

            // Now add any vertex that is on this segment
            Vector lineStart = prev.P, lineDirection = p.P.Minus(prev.P);
            foreach (SInter vtx in vertpts)
            {
                double t = vtx.P.Minus(lineStart).DivProjected(lineDirection);
                if (t > 0.0 && t < 1.0) il.Add(new SInter { P = vtx.P });
            }

            if (il.Count > 0)
            {
                // Sort them along the line, after refining, since that could reorder them.
                il = il.OrderBy(x => x.P.Minus(lineStart).DivProjected(lineDirection)).ToList();

                Vector prevp = new(Eps.VeryPositive, 0, 0);
                foreach (SInter pi in il)
                {
                    // An on-edge intersection gives the same point for both surfaces.
                    if (!prevp.Equals(pi.P)) ret.Pts.Add(new SCurvePt(pi.P, true));
                    prevp = pi.P;
                }
            }

            ret.Pts.Add(p);
            prev = p;
        }
        return ret;
    }

    /// <summary>
    /// Splitting makes extra pwl points, and may leave very short edges that could be removed
    /// within the chord tolerance; they are ugly and break the Booleans, so remove them.
    /// </summary>
    /// <param name="srfA">The first surface the curve trims.</param>
    /// <param name="srfB">The second surface the curve trims.</param>
    public void RemoveShortSegments(ShellSurface srfA, ShellSurface srfB)
    {
        if (Pts.Count <= 2) return;
        var remove = new bool[Pts.Count];

        Vector prev = Pts[0].P;
        for (int i = 1; i < Pts.Count - 1; i++)
        {
            SCurvePt sct = Pts[i], scn = Pts[i + 1];
            if (sct.Vertex)
            {
                prev = sct.P;
                continue;
            }

            // If the curve is exact and points are > 0.05 apart in t, the point is there
            // deliberately regardless of chord tolerance (e.g. small circles).
            double tprev = 0, t = 0, tnext = 0;
            if (IsExact)
            {
                tprev = Exact.ClosestPointTo(prev, mustConverge: true);
                t = Exact.ClosestPointTo(sct.P, mustConverge: true);
                tnext = Exact.ClosestPointTo(scn.P, mustConverge: true);
            }
            if (t - tprev > 0.05 && tnext - t > 0.05)
            {
                prev = sct.P;
                continue;
            }

            // Check against both surfaces; the chord tolerance can differ between them (a
            // circle on a cylinder is a straight line in uv, but not in a plane).
            bool mustKeep = false;
            for (int a = 0; a < 2; a++)
            {
                ShellSurface srf = a == 0 ? srfA : srfB;
                srf.S.ClosestPointTo(prev, out double pu, out double pv);
                srf.S.ClosestPointTo(scn.P, out double nu, out double nv);
                if (srf.S.ChordToleranceForEdge(new Vector(nu, nv, 0), new Vector(pu, pv, 0)) > Tolerances.ChordTolMm)
                {
                    mustKeep = true;
                }
            }

            if (mustKeep) prev = sct.P;
            else remove[i] = true; // and prev is unchanged
        }

        var kept = new List<SCurvePt>(Pts.Count);
        for (int i = 0; i < Pts.Count; i++)
        {
            if (!remove[i]) kept.Add(Pts[i]);
        }
        Pts = kept;
    }

    /// <summary>Formats the handle, the kind of curve and the surfaces it trims.</summary>
    public override string ToString() =>
        $"SCurve {H}: {(IsExact ? "exact deg " + Exact.Deg : "pwl")}, {Pts.Count} pts, surfaces {SurfA}/{SurfB}";
}
