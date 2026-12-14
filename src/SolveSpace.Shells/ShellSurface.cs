using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Shells;

/// <summary>
/// A rational polynomial surface of a shell, trimmed by curves of the shell (SolveSpace's
/// SSurface with its trim list; surface.cpp, raycast.cpp, boolean.cpp, surfinter.cpp). The
/// geometry is <see cref="S"/>; the trims refer to curves of the containing shell by handle.
/// </summary>
public sealed partial class ShellSurface : IHandled
{
    /// <inheritdoc/>
    public uint H { get; set; }

    /// <summary>The handle of this surface's copy in the result of a Boolean.</summary>
    public uint NewH;
    /// <summary>A general-purpose marker used by algorithms.</summary>
    public int Tag;

    /// <summary>The untrimmed surface.</summary>
    public SSurface S;

    /// <summary>The trims; together they bound the region of <see cref="S"/> that belongs to the shell.</summary>
    public List<STrimBy> Trim = new();

    /// <summary>For testing whether a point (u, v) on the surface lies inside the trim; made by
    /// <see cref="MakeClassifyingBsp"/>.</summary>
    public SBspUv? Bsp;
    /// <summary>The trim edges in xyz; made by <see cref="MakeClassifyingBsp"/>.</summary>
    public SEdgeList Edges = new();

    /// <summary>Creates a surface with no trims.</summary>
    /// <param name="s">The untrimmed surface (not copied).</param>
    public ShellSurface(SSurface s) { S = s; }

    /// <summary>The color of the surface, stored in <see cref="S"/>.</summary>
    public RgbaColor Color { get => S.Color; set => S.Color = value; }
    /// <summary>The face id of the surface, stored in <see cref="S"/>.</summary>
    public uint Face { get => S.Face; set => S.Face = value; }

    /// <summary>Whether the surface is bilinear (degree 1 in both directions); in a shell these are planes.</summary>
    public bool IsPlane => S.DegM == 1 && S.DegN == 1;

    /// <summary>A copy with its own geometry and trims (but no BSP or edges).</summary>
    public ShellSurface Clone() => new(S.Clone())
    {
        H = H, NewH = NewH, Tag = Tag, Trim = Trim.Select(t => t.Clone()).ToList(),
    };

    /// <summary>Scale, rotate, then translate, keeping the handle. A mirror (negative scale)
    /// is reversed, so the normal still points out of the shell.</summary>
    /// <param name="a">The source surface.</param>
    /// <param name="t">The translation, applied last.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor, applied first; negative to mirror.</param>
    /// <param name="includingTrims">Whether to transform the trims too, or leave the copy untrimmed.</param>
    public static ShellSurface FromTransformationOf(ShellSurface a, Vector t, Quaternion q, double scale,
                                                    bool includingTrims)
    {
        // This reverses the geometry if mirrored; the trims are reversed below.
        var ret = new ShellSurface(SSurface.FromTransformationOf(a.S, t, q, scale)) { H = a.H };
        if (includingTrims)
        {
            foreach (STrimBy stb in a.Trim)
            {
                STrimBy n = stb.Clone();
                n.Start = q.Rotate(n.Start.ScaledBy(scale)).Plus(t);
                n.Finish = q.Rotate(n.Finish.ScaledBy(scale)).Plus(t);
                if (scale < 0)
                {
                    n.Backwards = !n.Backwards;
                    (n.Start, n.Finish) = (n.Finish, n.Start);
                }
                ret.Trim.Add(n);
            }
        }
        return ret;
    }

    /// <summary>Reverse one parameter direction, which flips the normal, and so all the trims
    /// too. The trims are stored in xyz, so only their directions change.</summary>
    public void Reverse()
    {
        S.Reverse();
        foreach (STrimBy stb in Trim)
        {
            stb.Backwards = !stb.Backwards;
            (stb.Start, stb.Finish) = (stb.Finish, stb.Start);
        }
    }

    // ---- Trim edges --------------------------------------------------------------------

    /// <summary>The piecewise linear edges of the trim stb, along the curve sc.</summary>
    /// <param name="sel">The list to append the edges to; each edge carries the curve handle in AuxA and 1 in AuxB if backwards.</param>
    /// <param name="flags">Whether to make the edges in xyz or in uv.</param>
    /// <param name="sc">The trim curve.</param>
    /// <param name="stb">The trim.</param>
    public void MakeTrimEdgesInto(SEdgeList sel, MakeAs flags, SCurve sc, STrimBy stb)
    {
        Vector prev = Vector.Zero;
        bool inCurve = false;

        int first, last, increment;
        if (stb.Backwards)
        {
            first = sc.Pts.Count - 1;
            last = 0;
            increment = -1;
        }
        else
        {
            first = 0;
            last = sc.Pts.Count - 1;
            increment = 1;
        }
        for (int i = first; i != last + increment; i += increment)
        {
            Vector pt = sc.Pts[i].P, tpt;
            if (flags == MakeAs.Uv)
            {
                S.ClosestPointTo(pt, out double u, out double v);
                tpt = new Vector(u, v, 0);
            }
            else
            {
                tpt = pt;
            }

            if (inCurve) sel.AddEdge(prev, tpt, (int)sc.H, stb.Backwards ? 1 : 0);

            prev = tpt; // either uv or xyz, depending on flags

            if (pt.Equals(stb.Start)) inCurve = true;
            if (pt.Equals(stb.Finish)) inCurve = false;
        }
    }

    /// <summary>All our trims, piecewise linear, in uv or xyz. The curves are those of
    /// <paramref name="shell"/>, or if given their split copies in
    /// <paramref name="useCurvesFrom"/> (by <see cref="SCurve.NewH"/>).</summary>
    /// <param name="shell">The shell that holds the trim curves.</param>
    /// <param name="sel">The list to append the edges to.</param>
    /// <param name="flags">Whether to make the edges in xyz or in uv.</param>
    /// <param name="useCurvesFrom">A shell holding split copies of the curves, or <see langword="null"/>.</param>
    public void MakeEdgesInto(SShell shell, SEdgeList sel, MakeAs flags, SShell? useCurvesFrom = null)
    {
        foreach (STrimBy stb in Trim)
        {
            SCurve sc = shell.Curves.FindById(stb.Curve);
            if (useCurvesFrom != null) sc = useCurvesFrom.Curves.FindById(sc.NewH);
            MakeTrimEdgesInto(sel, flags, sc, stb);
        }
    }

    /// <summary>Build <see cref="Bsp"/> and <see cref="Edges"/> from our trims.</summary>
    /// <param name="shell">The shell that holds the trim curves.</param>
    /// <param name="useCurvesFrom">A shell holding split copies of the curves, or <see langword="null"/>.</param>
    public void MakeClassifyingBsp(SShell shell, SShell? useCurvesFrom)
    {
        var el = new SEdgeList();
        MakeEdgesInto(shell, el, MakeAs.Uv, useCurvesFrom);
        Bsp = SBspUv.From(el, S);

        Edges = new SEdgeList();
        MakeEdgesInto(shell, Edges, MakeAs.Xyz, useCurvesFrom);
    }

    /// <summary>Replace the trims by the chains of edges (from the curve auxA, backwards if
    /// auxB) in el; in uv if <paramref name="asUv"/>, else xyz.</summary>
    /// <param name="el">The edges, as made by <see cref="MakeTrimEdgesInto"/>; their tags are changed.</param>
    /// <param name="asUv">Whether the edges are in uv rather than xyz.</param>
    public void TrimFromEdgeList(SEdgeList el, bool asUv)
    {
        el.ClearTags();
        for (;;)
        {
            // Find an edge, any edge; we'll start from there.
            SEdge? se = el.L.FirstOrDefault(e => e.Tag == 0);
            if (se == null) break;
            se.Tag = 1;
            var stb = new STrimBy { Start = se.A, Finish = se.B, Curve = (uint)se.AuxA, Backwards = se.AuxB != 0 };

            // Find adjoining edges from the same curve; those are merged into a single trim.
            bool merged;
            do
            {
                merged = false;
                foreach (SEdge e in el.L)
                {
                    if (e.Tag != 0) continue;
                    if (e.AuxA != (int)stb.Curve) continue;
                    if ((e.AuxB != 0) != stb.Backwards) continue;

                    if (e.A.Equals(stb.Finish))
                    {
                        stb.Finish = e.B;
                        e.Tag = 1;
                        merged = true;
                    }
                    else if (e.B.Equals(stb.Start))
                    {
                        stb.Start = e.A;
                        e.Tag = 1;
                        merged = true;
                    }
                }
            } while (merged);

            if (asUv)
            {
                stb.Start = S.PointAt(stb.Start.X, stb.Start.Y);
                stb.Finish = S.PointAt(stb.Finish.X, stb.Finish.Y);
            }
            Trim.Add(stb);
        }
    }

    // ---- Exact section edges -------------------------------------------------------------

    /// <summary>The exact tangent to the intersection of two surfaces at p, along dir.</summary>
    /// <param name="p">A point on both surfaces.</param>
    /// <param name="srfA">The first surface.</param>
    /// <param name="srfB">The second surface.</param>
    /// <param name="dir">The rough direction wanted; the result points the same way.</param>
    /// <returns>A unit tangent vector.</returns>
    public static Vector ExactSurfaceTangentAt(Vector p, SSurface srfA, SSurface srfB, Vector dir)
    {
        Point2d puva = srfA.ClosestPointTo(p), puvb = srfB.ClosestPointTo(p);
        Vector ts = srfA.NormalAt(puva).Cross(srfB.NormalAt(puvb)).WithMagnitude(1);
        return ts.Dot(dir) < 0 ? ts.ScaledBy(-1) : ts;
    }

    /// <summary>
    /// Our trims as curves: exact trims (and, if there is no edge list, approximations of
    /// the inexact ones as cubics) go into <paramref name="sbl"/>, the rest into
    /// <paramref name="sel"/> as piecewise linear edges.
    /// </summary>
    /// <param name="shell">The shell that holds the trim curves.</param>
    /// <param name="sel">The list for piecewise linear edges, or <see langword="null"/>.</param>
    /// <param name="sbl">The list for curves, or <see langword="null"/>.</param>
    public void MakeSectionEdgesInto(SShell shell, SEdgeList? sel, List<SBezier>? sbl)
    {
        foreach (STrimBy stb in Trim)
        {
            SCurve sc = shell.Curves.FindById(stb.Curve);
            SBezier sb = sc.Exact;

            if (sbl != null && sc.IsExact && (sb.Deg != 1 || sel == null))
            {
                double ts, tf;
                if (stb.Backwards)
                {
                    tf = sb.ClosestPointTo(stb.Start);
                    ts = sb.ClosestPointTo(stb.Finish);
                }
                else
                {
                    ts = sb.ClosestPointTo(stb.Start);
                    tf = sb.ClosestPointTo(stb.Finish);
                }
                var (_, keepAft) = sb.SplitAt(ts);
                // In the kept piece, ts..1 now runs 0..1, so rescale tf.
                tf = (tf - ts) / (1 - ts);
                var (keepBef, _) = keepAft.SplitAt(tf);
                sbl.Add(keepBef);
            }
            else if (sbl != null && sel == null && !sc.IsExact)
            {
                // Approximate this trim curve by piecewise cubic sections.
                SSurface srfA = shell.Surfaces.FindById(sc.SurfA).S, srfB = shell.Surfaces.FindById(sc.SurfB).S;
                Vector s = stb.Backwards ? stb.Finish : stb.Start, f = stb.Backwards ? stb.Start : stb.Finish;

                int sp = sc.Pts.FindIndex(x => s.Equals(x.P));
                if (sp < 0) return;
                int fp = sc.Pts.FindIndex(sp, x => f.Equals(x.P));
                if (fp < 0) return;

                while (sp < fp)
                {
                    // Try the entire span as a single cubic, then shorter ones.
                    int fpt = fp;
                    for (;;)
                    {
                        Vector st = sc.Pts[sp].P, ft = sc.Pts[fpt].P, sf = ft.Minus(st);
                        double m = sf.Magnitude() / 3;
                        Vector stan = ExactSurfaceTangentAt(st, srfA, srfB, sf),
                               ftan = ExactSurfaceTangentAt(ft, srfA, srfB, sf);
                        SBezier cb = SBezier.From(st, st.Plus(stan.WithMagnitude(m)),
                                                  ft.Minus(ftan.WithMagnitude(m)), ft);

                        bool tooFar = false;
                        for (int i = sp + 1; i <= fpt - 1; i++)
                        {
                            Vector p = sc.Pts[i].P;
                            double t = cb.ClosestPointTo(p, mustConverge: false);
                            if (cb.PointAt(t).Minus(p).Magnitude() > Tolerances.ChordTolMm / 2)
                            {
                                tooFar = true;
                                break;
                            }
                        }
                        if (tooFar)
                        {
                            fpt--;
                            continue;
                        }
                        sbl.Add(cb);
                        break;
                    }
                    sp = fpt;
                }
            }
            else if (sel != null)
            {
                MakeTrimEdgesInto(sel, MakeAs.Xyz, sc, stb);
            }
        }
    }

    // ---- Triangulation -------------------------------------------------------------------

    /// <summary>
    /// Find two visits i &lt; j to the same vertex of a contour, with at least three edges
    /// between them and three around the rest; anything less is a repeated point or an edge
    /// that doubles back.
    /// </summary>
    private static bool FindRepeatedVertex(SContour sc, out int pi, out int pj)
    {
        pi = pj = 0;
        // The last point is the first one again, closing the contour.
        int n = sc.L.Count - 1;
        if (n < 6) return false;

        int[] byX = Enumerable.Range(0, n).OrderBy(k => sc.L[k].P.X).ToArray();
        for (int a = 0; a < n; a++)
        {
            for (int b = a + 1; b < n && sc.L[byX[b]].P.X - sc.L[byX[a]].P.X <= Eps.Length; b++)
            {
                int i = Math.Min(byX[a], byX[b]), j = Math.Max(byX[a], byX[b]);
                if (!sc.L[i].P.Equals(sc.L[j].P)) continue;
                if (j - i < 3 || n - (j - i) < 3) continue;
                pi = i;
                pj = j;
                return true;
            }
        }
        return false;
    }

    /// <summary>A trimmed surface can be in pieces that touch at a vertex, and its contour
    /// may then pass through that vertex twice; split such contours there.</summary>
    private static void SplitContoursAtRepeatedVertices(SPolygon poly)
    {
        for (int c = 0; c < poly.L.Count; c++)
        {
            while (FindRepeatedVertex(poly.L[c], out int i, out int j))
            {
                SContour sc = poly.L[c];
                var loop = new SContour();
                for (int k = i; k <= j; k++) loop.AddPoint(sc.L[k].P);
                sc.L.RemoveRange(i + 1, j - i);
                poly.L.Add(loop);
            }
        }
    }

    /// <summary>Triangulate the trimmed surface into sm, with outward normals. Returns false
    /// if the trim polygon could not be assembled or triangulated.</summary>
    /// <param name="shell">The shell that holds the trim curves.</param>
    /// <param name="sm">The mesh to add the triangles to.</param>
    public bool TriangulateInto(SShell shell, SMesh sm)
    {
        var el = new SEdgeList();
        MakeEdgesInto(shell, el, MakeAs.Uv);

        var poly = new SPolygon();
        if (!el.AssemblePolygon(poly, keepDir: true)) return false;
        SplitContoursAtRepeatedVertices(poly);

        var uv = new SMesh();
        bool ok = IsPlane ? poly.UvTriangulateInto(uv, S) : poly.UvGridTriangulateInto(uv, S);

        var meta = new STriMeta(Face, Color);
        foreach (STriangle t in uv.L)
        {
            var st = new STriangle(S.PointAt(t.A.X, t.A.Y), S.PointAt(t.B.X, t.B.Y), S.PointAt(t.C.X, t.C.Y))
            {
                Meta = meta,
                An = S.NormalAt(t.A.X, t.A.Y),
                Bn = S.NormalAt(t.B.X, t.B.Y),
                Cn = S.NormalAt(t.C.X, t.C.Y),
            };
            // The contour direction is opposite to the triangles'.
            st.FlipNormal();
            sm.AddTriangle(st);
        }
        return ok;
    }

    // ---- Ray casting -----------------------------------------------------------------------

    /// <summary>
    /// All points where the line through a and b meets this surface, added to l. If
    /// asSegment, only those strictly within the segment. If trimmed, only those inside
    /// (or on) the trim. Tangent points are reported only if inclTangent (for the
    /// closed-form cylinder case).
    /// </summary>
    /// <param name="a">The first point of the line.</param>
    /// <param name="b">The second point of the line.</param>
    /// <param name="l">The list to add the intersections to.</param>
    /// <param name="asSegment">Whether to intersect only the open segment from a to b.</param>
    /// <param name="trimmed">Whether to drop points outside the trim.</param>
    /// <param name="inclTangent">Whether to report points where the line is tangent to a cylinder.</param>
    public void AllPointsIntersecting(Vector a, Vector b, List<SInter> l, bool asSegment, bool trimmed,
                                      bool inclTangent)
    {
        if (S.LineEntirelyOutsideBbox(a, b, asSegment)) return;

        Vector ba = b.Minus(a);
        double bam = ba.Magnitude();

        var inters = new List<Point2d>();

        // Special cases that we can quickly solve in closed form, or general numerical.
        if (IsPlane)
        {
            Vector n = S.NormalAt(0, 0).WithMagnitude(1);
            double d = n.Dot(S.PointAt(0, 0));
            // Trim to the line segment now if requested.
            if (!asSegment ||
                (n.Dot(a) > d + Eps.Length && n.Dot(b) < d - Eps.Length) ||
                (n.Dot(b) > d + Eps.Length && n.Dot(a) < d - Eps.Length))
            {
                Vector p = Vector.AtIntersectionOfPlaneAndLine(n, d, a, b, out bool parallel);
                if (!parallel) inters.Add(S.ClosestPointTo(p));
            }
        }
        else if (S.IsCylinder(out Vector axis, out Vector center, out double radius, out Vector start, out Vector finish))
        {
            Vector ab = b.Minus(a);
            // Edge parallel to the axis of the cylinder: no intersection points.
            if (axis.Cross(ab).Magnitude() < Eps.Length) return;

            // A coordinate system centered on the circle, with the edge horizontal
            Vector n = axis.WithMagnitude(1);
            Vector u = ab.Minus(n.ScaledBy(ab.Dot(n))).WithMagnitude(1);
            Vector v = n.Cross(u);
            Point2d ap = a.Minus(center).DotInToCsys(u, v, n).ProjectXy(),
                    bp = b.Minus(center).DotInToCsys(u, v, n).ProjectXy(),
                    sp = start.Minus(center).DotInToCsys(u, v, n).ProjectXy(),
                    fp = finish.Minus(center).DotInToCsys(u, v, n).ProjectXy();

            double thetas = Math.Atan2(sp.Y, sp.X), thetaf = Math.Atan2(fp.Y, fp.X);

            var ip = new List<Point2d>();
            // A line within Eps of the radius may still cross the circle at two points much
            // farther apart than that; so decide on the half-chord.
            double xint = Math.Abs(ap.Y) < radius ? Math.Sqrt(radius * radius - ap.Y * ap.Y) : 0;
            if (xint > Eps.Length)
            {
                ip.Add(new Point2d(-xint, ap.Y));
                ip.Add(new Point2d(xint, ap.Y));
            }
            else if (Math.Abs(Math.Abs(ap.Y) - radius) < Eps.Length)
            {
                if (inclTangent) ip.Add(new Point2d(0, ap.Y));
            }
            foreach (Point2d ipt in ip)
            {
                double t = ipt.Minus(ap).DivProjected(bp.Minus(ap));
                // This is a point on the circle; but is it on the arc?
                Point2d pp = ap.Plus(bp.Minus(ap).ScaledBy(t));
                double theta = Math.Atan2(pp.Y, pp.X);
                double dp = MathUtil.WrapSymmetric(theta - thetas, 2 * Math.PI),
                       df = MathUtil.WrapSymmetric(thetaf - thetas, 2 * Math.PI);
                double tol = Eps.Length / radius;

                if ((df > 0 && (dp < -tol || dp > df + tol)) ||
                    (df < 0 && (dp > tol || dp < df - tol)))
                {
                    continue;
                }

                Vector p = a.Plus(b.Minus(a).ScaledBy(t));
                inters.Add(S.ClosestPointTo(p));
            }
        }
        else
        {
            // General numerical solution by subdivision, fallback
            inters.AddRange(S.AllPointsIntersectingUntrimmed(a, b, asSegment));
        }

        // Remove duplicate intersection points
        var unique = new List<Point2d>();
        foreach (Point2d p in inters)
        {
            if (!unique.Any(q => q.Equals(p))) unique.Add(p);
        }

        foreach (Point2d puv in unique)
        {
            // Make sure the point lies within the finite line segment
            Vector pxyz = S.PointAt(puv.X, puv.Y);
            double t = pxyz.Minus(a).DivProjected(ba);
            if (asSegment && (t > 1 - Eps.Length / bam || t < Eps.Length / bam)) continue;

            // And that it lies inside our trim region
            BspClass c = Bsp?.ClassifyPoint(puv, default, S) ?? BspClass.Outside;
            if (trimmed && c == BspClass.Outside) continue;

            l.Add(new SInter
            {
                P = pxyz,
                SurfNormal = S.NormalAt(puv.X, puv.Y),
                PInter = puv,
                Srf = this,
                OnEdge = c != BspClass.Inside,
            });
        }
    }

    // ---- Coincidence ---------------------------------------------------------------------

    /// <summary>Are two surfaces coincident, with the same (or opposite) normals? Handles
    /// planes only.</summary>
    /// <param name="ss">The other surface.</param>
    /// <param name="sameNormal">Whether the normals must point the same way (else opposite ways).</param>
    public bool CoincidentWith(ShellSurface ss, bool sameNormal)
    {
        if (!IsPlane || !ss.IsPlane) return false;

        Vector p = S.Ctrl[0, 0];
        Vector n = S.NormalAt(0, 0).WithMagnitude(1);
        double d = n.Dot(p);
        if (!ss.S.CoincidentWithPlane(n, d)) return false;

        Vector n2 = ss.S.NormalAt(0, 0);
        return sameNormal ? n2.Dot(n) >= 0 : n2.Dot(n) <= 0;
    }

    /// <summary>Does this plane contain the whole of the (exact) curve?</summary>
    /// <param name="sc">The curve; inexact curves are never contained.</param>
    public bool ContainsPlaneCurve(SCurve sc)
    {
        if (!IsPlane || !sc.IsExact) return false;

        Vector n = S.NormalAt(0, 0).WithMagnitude(1);
        double d = n.Dot(S.Ctrl[0, 0]);
        for (int i = 0; i <= sc.Exact.Deg; i++)
        {
            if (Math.Abs(n.Dot(sc.Exact.Ctrl[i]) - d) > Eps.Length) return false;
        }
        return true;
    }

    /// <summary>Formats the handle, degrees and number of trims.</summary>
    public override string ToString() => $"ShellSurface {H}: degree ({S.DegM}, {S.DegN}), {Trim.Count} trims";
}
