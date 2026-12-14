namespace SolveSpace.Geometry;

/// <summary>
/// A rational Bezier curve of degree 1 to 3 (src/srf/surface.h, src/srf/ratpoly.cpp,
/// src/srf/curve.cpp). Lines, circular arcs (degree 2, middle weight cos(theta/2)) and
/// cubic splines are all represented exactly.
/// </summary>
public sealed class SBezier
{
    /// <summary>A general-purpose marker used by algorithms, e.g. when assembling loops.</summary>
    public int Tag;
    /// <summary>Auxiliary data carried with the curve (in SolveSpace, e.g. the style).</summary>
    public int AuxA, AuxB;
    /// <summary>The degree of the curve, 1 to 3; it has <c>Deg + 1</c> control points.</summary>
    public int Deg;
    /// <summary>The control points; only the first <c>Deg + 1</c> are used.</summary>
    public readonly Vector[] Ctrl = new Vector[4];
    /// <summary>The weights of the control points; all 1 for a non-rational curve.</summary>
    public readonly double[] Weight = new double[4];
    /// <summary>
    /// The identifier of the sketch entity the curve came from. Shells built from the curve
    /// use it as the face identifier of the surfaces it sweeps.
    /// </summary>
    public uint Entity;

    /// <summary>A deep copy of the curve (control points and weights are copied).</summary>
    public SBezier Clone()
    {
        var b = new SBezier { Tag = Tag, AuxA = AuxA, AuxB = AuxB, Deg = Deg, Entity = Entity };
        Array.Copy(Ctrl, b.Ctrl, 4);
        Array.Copy(Weight, b.Weight, 4);
        return b;
    }

    // ---- Construction ----------------------------------------------------------------

    private static SBezier FromHomogeneous(params Vector4[] p)
    {
        var ret = new SBezier { Deg = p.Length - 1 };
        for (int i = 0; i < p.Length; i++)
        {
            ret.Weight[i] = p[i].W;
            ret.Ctrl[i] = p[i].PerspectiveProject();
        }
        return ret;
    }

    /// <summary>A rational curve of degree 1 from homogeneous control points.</summary>
    /// <param name="p0">The first control point.</param>
    /// <param name="p1">The last control point.</param>
    public static SBezier From(Vector4 p0, Vector4 p1) => FromHomogeneous(p0, p1);
    /// <summary>A rational quadratic from homogeneous control points.</summary>
    /// <param name="p0">The first control point.</param>
    /// <param name="p1">The middle control point.</param>
    /// <param name="p2">The last control point.</param>
    public static SBezier From(Vector4 p0, Vector4 p1, Vector4 p2) => FromHomogeneous(p0, p1, p2);
    /// <summary>A rational cubic from homogeneous control points.</summary>
    /// <param name="p0">The first control point.</param>
    /// <param name="p1">The second control point.</param>
    /// <param name="p2">The third control point.</param>
    /// <param name="p3">The last control point.</param>
    public static SBezier From(Vector4 p0, Vector4 p1, Vector4 p2, Vector4 p3) =>
        FromHomogeneous(p0, p1, p2, p3);

    /// <summary>A line segment.</summary>
    /// <param name="p0">The start point.</param>
    /// <param name="p1">The end point.</param>
    public static SBezier From(Vector p0, Vector p1) => From(p0.Project4d(), p1.Project4d());

    /// <summary>A (non-rational) quadratic.</summary>
    /// <param name="p0">The first control point.</param>
    /// <param name="p1">The middle control point.</param>
    /// <param name="p2">The last control point.</param>
    public static SBezier From(Vector p0, Vector p1, Vector p2) =>
        From(p0.Project4d(), p1.Project4d(), p2.Project4d());

    /// <summary>A (non-rational) cubic.</summary>
    /// <param name="p0">The first control point.</param>
    /// <param name="p1">The second control point.</param>
    /// <param name="p2">The third control point.</param>
    /// <param name="p3">The last control point.</param>
    public static SBezier From(Vector p0, Vector p1, Vector p2, Vector p3) =>
        From(p0.Project4d(), p1.Project4d(), p2.Project4d(), p3.Project4d());

    /// <summary>
    /// An exact circular arc of less than 180 degrees, as a rational quadratic: the middle
    /// control point is where the end tangents meet, with weight cos(theta/2). The arc goes
    /// counter-clockwise about <paramref name="normal"/> from start to finish.
    /// </summary>
    /// <param name="center">The center of the circle.</param>
    /// <param name="normal">The axis of the circle.</param>
    /// <param name="start">The start point of the arc.</param>
    /// <param name="dtheta">The swept angle in radians; its magnitude must be less than π.</param>
    /// <exception cref="ArgumentOutOfRangeException">The arc is 180 degrees or more.</exception>
    public static SBezier ArcFrom(Vector center, Vector normal, Vector start, double dtheta)
    {
        if (Math.Abs(dtheta) >= Math.PI - 1e-9)
            throw new ArgumentOutOfRangeException(nameof(dtheta), "Arc must be less than 180 degrees; split it.");

        Vector finish = start.RotatedAbout(center, normal, dtheta);
        double w = Math.Cos(dtheta / 2);
        Vector mid = start.Plus(finish).ScaledBy(0.5);
        Vector ct = mid.Minus(center).ScaledBy(1 / (w * w)).Plus(center);
        return From(Vector4.From(1, start), Vector4.From(w, ct), Vector4.From(1, finish));
    }

    /// <summary>A full or partial circle split into rational quadratic arcs of at most 90
    /// degrees each, which is how SolveSpace represents circles and arcs.</summary>
    /// <param name="center">The center of the circle.</param>
    /// <param name="normal">The axis of the circle; the arc goes counter-clockwise about it.</param>
    /// <param name="start">The start point of the arc.</param>
    /// <param name="dtheta">The swept angle in radians; 2π for a full circle.</param>
    /// <returns>The arcs in order from <paramref name="start"/>.</returns>
    public static List<SBezier> CircleArcs(Vector center, Vector normal, Vector start, double dtheta)
    {
        var list = new List<SBezier>();
        int n = Math.Max(1, (int)Math.Ceiling(Math.Abs(dtheta) / (Math.PI / 2) - 1e-9));
        double step = dtheta / n;
        Vector p = start;
        for (int i = 0; i < n; i++)
        {
            SBezier arc = ArcFrom(center, normal, p, step);
            list.Add(arc);
            p = arc.Finish();
        }
        return list;
    }

    /// <summary>The start point of the curve (the first control point).</summary>
    public Vector Start() => Ctrl[0];
    /// <summary>The end point of the curve (the last control point).</summary>
    public Vector Finish() => Ctrl[Deg];

    // ---- Evaluation ------------------------------------------------------------------

    /// <summary>The point on the curve at parameter <paramref name="t"/>.</summary>
    /// <param name="t">The parameter, from 0 at the start to 1 at the finish.</param>
    public Vector PointAt(double t)
    {
        Vector pt = Vector.Zero;
        double d = 0;
        for (int i = 0; i <= Deg; i++)
        {
            double b = Bernstein.Value(i, Deg, t);
            pt = pt.Plus(Ctrl[i].ScaledBy(b * Weight[i]));
            d += Weight[i] * b;
        }
        return pt.ScaledBy(1.0 / d);
    }

    /// <summary>The derivative of the curve with respect to its parameter (not normalized).</summary>
    /// <param name="t">The parameter, from 0 at the start to 1 at the finish.</param>
    public Vector TangentAt(double t)
    {
        Vector pt = Vector.Zero, ptP = Vector.Zero;
        double d = 0, dP = 0;
        for (int i = 0; i <= Deg; i++)
        {
            double b = Bernstein.Value(i, Deg, t), bp = Bernstein.Derivative(i, Deg, t);
            pt = pt.Plus(Ctrl[i].ScaledBy(b * Weight[i]));
            d += Weight[i] * b;
            ptP = ptP.Plus(Ctrl[i].ScaledBy(bp * Weight[i]));
            dP += Weight[i] * bp;
        }
        // quotient rule; f(t) = n(t)/d(t), so f' = (n'*d - n*d')/(d^2)
        return ptP.ScaledBy(d).Minus(pt.ScaledBy(dP)).ScaledBy(1.0 / (d * d));
    }

    /// <summary>The parameter of the point on the curve closest to p: a coarse search, then
    /// Newton's method.</summary>
    /// <param name="p">The point to project onto the curve.</param>
    /// <param name="mustConverge">If <see langword="false"/>, fewer Newton iterations are made; use this when a rough answer is enough.</param>
    public double ClosestPointTo(Vector p, bool mustConverge = true) => ClosestPointTo(p, mustConverge, out _);

    /// <summary>
    /// The parameter of the point on the curve closest to <paramref name="p"/>, reporting
    /// whether Newton's method converged.
    /// </summary>
    /// <param name="p">The point to project onto the curve.</param>
    /// <param name="mustConverge">If <see langword="false"/>, fewer Newton iterations are made.</param>
    /// <param name="converged">Set to <see langword="true"/> if the curve passes through <paramref name="p"/> within <see cref="Eps.Ratpoly"/>.</param>
    public double ClosestPointTo(Vector p, bool mustConverge, out bool converged)
    {
        double minDist = Eps.VeryPositive;
        double t = 0;
        double res = Deg <= 2 ? 7.0 : 20.0;
        for (int i = 0; i < (int)res; i++)
        {
            double tryt = i / res;
            double d = PointAt(tryt).Minus(p).Magnitude();
            if (d < minDist)
            {
                t = tryt;
                minDist = d;
            }
        }

        for (int i = 0; i < (mustConverge ? 15 : 5); i++)
        {
            Vector p0 = PointAt(t);
            if (p0.Equals(p, Eps.Ratpoly))
            {
                converged = true;
                return t;
            }
            Vector dp = TangentAt(t);
            Vector pc = p.ClosestPointOnLine(p0, dp);
            t += pc.Minus(p0).DivProjected(dp);
        }
        converged = false;
        return t;
    }

    /// <summary>Find a point on both this curve and <paramref name="sbb"/>, starting from the
    /// guess in <paramref name="p"/>, by alternating Newton steps on both.</summary>
    /// <param name="sbb">The other curve.</param>
    /// <param name="p">On entry, the initial guess; on success, the common point.</param>
    /// <returns><see langword="true"/> if the iteration converged.</returns>
    public bool PointOnThisAndCurve(SBezier sbb, ref Vector p)
    {
        double ta = ClosestPointTo(p, false);
        double tb = sbb.ClosestPointTo(p, false);

        for (int i = 0; i < 20; i++)
        {
            Vector pa = PointAt(ta), pb = sbb.PointAt(tb),
                   da = TangentAt(ta), db = sbb.TangentAt(tb);

            if (pa.Equals(pb, Eps.Ratpoly))
            {
                p = pa;
                return true;
            }
            var (tta, ttb) = Vector.ClosestPointBetweenLines(pa, da, pb, db);
            ta += tta;
            tb += ttb;
        }
        return false;
    }

    /// <summary>As <see cref="PointOnThisAndCurve"/>, but rejects parallel (tangent)
    /// configurations, where Newton's method would not really converge.</summary>
    /// <param name="curve">The other curve.</param>
    /// <param name="p">On entry, the initial guess; on success, the common point.</param>
    /// <returns><see langword="true"/> if a transversal intersection was found.</returns>
    public bool PointOnNonparallelCurve(SBezier curve, ref Vector p)
    {
        if (Deg + curve.Deg == 2)
        {
            // check for parallel lines
            Vector d1 = Ctrl[1].Minus(Ctrl[0]).WithMagnitude(1.0);
            Vector d2 = curve.Ctrl[1].Minus(curve.Ctrl[0]).WithMagnitude(1.0);
            if (d1.Cross(d2).Magnitude() < Eps.Length) return false;
        }
        if (!PointOnThisAndCurve(curve, ref p)) return false;

        double ta = ClosestPointTo(p, false);
        double tb = curve.ClosestPointTo(p, false);
        Vector da = TangentAt(ta).WithMagnitude(1), db = curve.TangentAt(tb).WithMagnitude(1);
        return da.Cross(db).Magnitude() >= Eps.Length;
    }

    /// <summary>Split at parameter t by de Casteljau's algorithm in homogeneous
    /// coordinates.</summary>
    /// <param name="t">The parameter at which to split.</param>
    /// <returns>The part from 0 to t and the part from t to 1, each reparameterized to [0, 1].</returns>
    /// <exception cref="InvalidOperationException">The degree is not 1, 2 or 3.</exception>
    public (SBezier before, SBezier after) SplitAt(double t)
    {
        var ct = new Vector4[4];
        for (int i = 0; i <= Deg; i++) ct[i] = Vector4.From(Weight[i], Ctrl[i]);

        switch (Deg)
        {
            case 1:
            {
                Vector4 cts = Vector4.Blend(ct[0], ct[1], t);
                return (From(ct[0], cts), From(cts, ct[1]));
            }
            case 2:
            {
                Vector4 ct01 = Vector4.Blend(ct[0], ct[1], t),
                        ct12 = Vector4.Blend(ct[1], ct[2], t),
                        cts = Vector4.Blend(ct01, ct12, t);
                return (From(ct[0], ct01, cts), From(cts, ct12, ct[2]));
            }
            case 3:
            {
                Vector4 ct01 = Vector4.Blend(ct[0], ct[1], t),
                        ct12 = Vector4.Blend(ct[1], ct[2], t),
                        ct23 = Vector4.Blend(ct[2], ct[3], t),
                        ct01_12 = Vector4.Blend(ct01, ct12, t),
                        ct12_23 = Vector4.Blend(ct12, ct23, t),
                        cts = Vector4.Blend(ct01_12, ct12_23, t);
                return (From(ct[0], ct01, ct01_12, cts), From(cts, ct12_23, ct23, ct[3]));
            }
            default:
                throw new InvalidOperationException("Unexpected degree of spline");
        }
    }

    // ---- Piecewise linear approximation ----------------------------------------------

    /// <summary>
    /// Split into line segments that deviate from the curve by no more than
    /// <paramref name="chordTol"/> (0 means <see cref="Tolerances.ChordTolMm"/>).
    /// <paramref name="maxDt"/> forces spans no longer than that in t (0 means 1 for
    /// lines and 0.25 for curves, so that circles become at least 16-gons). Returns the
    /// vertices, start and finish included.
    /// </summary>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public List<Vector> MakePwl(double chordTol = 0, double maxDt = 0)
    {
        var l = new List<Vector>();
        MakePwlInto(l, chordTol, maxDt);
        return l;
    }

    /// <summary>
    /// As <see cref="MakePwl"/>, but appends the vertices to <paramref name="l"/>. Lines are
    /// not split unless <paramref name="maxDt"/> asks for it, so their end points are exact.
    /// </summary>
    /// <param name="l">The list to append to.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public void MakePwlInto(List<Vector> l, double chordTol = 0, double maxDt = 0)
    {
        List<double> ts = MakePwlParams(chordTol, maxDt);
        l.Add(Ctrl[0]);
        // don't split first degree (lines) unless asked to: then the end is exact
        if (ts.Count == 2 && Deg == 1)
        {
            l.Add(Ctrl[1]);
            return;
        }
        for (int i = 1; i < ts.Count; i++) l.Add(PointAt(ts[i]));
    }

    /// <summary>
    /// The parameters t (from 0 to 1) of the vertices of the piecewise linear
    /// approximation, as used by <see cref="MakePwl"/>. Surfaces built from this curve can
    /// use them so that their meshes share vertices with it.
    /// </summary>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public List<double> MakePwlParams(double chordTol = 0, double maxDt = 0)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        if (maxDt == 0.0) maxDt = Deg == 1 ? 1.0 : 0.25;

        var l = new List<double> { 0.0 };
        if (Deg == 1 && maxDt >= 1.0)
        {
            l.Add(1.0);
        }
        else
        {
            MakePwlInitialWorker(l, 0.0, 0.5, chordTol, maxDt);
            MakePwlInitialWorker(l, 0.5, 1.0, chordTol, maxDt);
        }
        return l;
    }

    /// <summary>The piecewise linear approximation as a list of edges.</summary>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="maxDt">The longest allowed span in t; 0 for the default.</param>
    public List<SEdge> MakePwlEdges(double chordTol = 0, double maxDt = 0)
    {
        List<Vector> lv = MakePwl(chordTol, maxDt);
        var edges = new List<SEdge>(lv.Count);
        for (int i = 1; i < lv.Count; i++) edges.Add(new SEdge(lv[i - 1], lv[i]));
        return edges;
    }

    private void MakePwlWorker(List<double> l, double ta, double tb, double chordTol, double maxDt)
    {
        Vector pa = PointAt(ta), pb = PointAt(tb), pm = PointAt((ta + tb) / 2.0);
        double d = pm.DistanceToLine(pa, pb.Minus(pa));

        double step = 1.0 / Tolerances.MaxSegments;
        if (((tb - ta) < step || d < chordTol) && (tb - ta) <= maxDt)
        {
            // A previous call has already added the beginning of our interval.
            l.Add(tb);
        }
        else
        {
            double tm = (ta + tb) / 2;
            MakePwlWorker(l, ta, tm, chordTol, maxDt);
            MakePwlWorker(l, tm, tb, chordTol, maxDt);
        }
    }

    private void MakePwlInitialWorker(List<double> l, double ta, double tb, double chordTol, double maxDt)
    {
        Vector pa = PointAt(ta), pb = PointAt(tb);
        Vector pm1 = PointAt(ta + (tb - ta) * 0.25),
               pm2 = PointAt(ta + (tb - ta) * 0.5),
               pm3 = PointAt(ta + (tb - ta) * 0.75);
        Vector dir = pb.Minus(pa);

        double d = Math.Max(pm1.DistanceToLine(pa, dir),
                   Math.Max(pm2.DistanceToLine(pa, dir), pm3.DistanceToLine(pa, dir)));

        double step = 1.0 / Tolerances.MaxSegments;
        if (((tb - ta) < step || d < chordTol) && (tb - ta) <= maxDt)
        {
            l.Add(tb);
        }
        else
        {
            double tm = (ta + tb) / 2;
            MakePwlWorker(l, ta, tm, chordTol, maxDt);
            MakePwlWorker(l, tm, tb, chordTol, maxDt);
        }
    }

    /// <summary>Approximate by non-rational cubics (for export formats that lack rational
    /// curves), matching position and tangent at the ends of each piece.</summary>
    /// <param name="bl">The list to append the cubics to.</param>
    /// <param name="tolerance">The largest allowed deviation, checked at t = 1/4, 1/2 and 3/4.</param>
    /// <param name="depth">The current recursion depth; at most 4 levels of splitting are made.</param>
    public void MakeNonrationalCubicInto(List<SBezier> bl, double tolerance, int depth = 0)
    {
        Vector t0 = TangentAt(0), t1 = TangentAt(1);
        SBezier bnr = From(Start(), Start().Plus(t0.ScaledBy(1.0 / 3)),
                           Finish().Minus(t1.ScaledBy(1.0 / 3)), Finish());

        bool closeEnough = true;
        for (int i = 1; i <= 3; i++)
        {
            double t = i / 4.0;
            if (PointAt(t).Minus(bnr.PointAt(t)).Magnitude() > tolerance) closeEnough = false;
        }

        if (closeEnough || depth > 3)
        {
            bl.Add(this);
        }
        else
        {
            var (bef, aft) = SplitAt(0.5);
            bef.MakeNonrationalCubicInto(bl, tolerance, depth + 1);
            aft.MakeNonrationalCubicInto(bl, tolerance, depth + 1);
        }
    }

    // ---- Intersections ---------------------------------------------------------------

    /// <summary>All intersections with another curve: intersect the piecewise
    /// linearizations, then refine each crossing onto both curves.</summary>
    /// <param name="sbb">The other curve.</param>
    /// <param name="chordTol">The chord tolerance for the linearizations; 0 for the global default.</param>
    /// <returns>The distinct intersection points.</returns>
    public List<Vector> AllIntersectionsWith(SBezier sbb, double chordTol = 0)
    {
        List<SEdge> sea = MakePwlEdges(chordTol), seb = sbb.MakePwlEdges(chordTol);
        var raw = new List<Vector>();
        foreach (SEdge a in sea)
        {
            foreach (SEdge b in seb)
            {
                if (b.EdgeCrosses(a.A, a.B, out Vector pi)) raw.Add(pi);
            }
        }

        var result = new List<Vector>();
        foreach (Vector r in raw)
        {
            Vector p = r;
            if (PointOnThisAndCurve(sbb, ref p) && !result.Any(q => q.Equals(p))) result.Add(p);
        }
        return result;
    }

    // ---- Misc ------------------------------------------------------------------------

    /// <summary>
    /// Grows the range [umin, umax] to include the projections of the control points onto
    /// <paramref name="u"/>; by the convex hull property, the curve lies within it.
    /// </summary>
    /// <param name="u">The projection direction.</param>
    /// <param name="orig">The origin of the projection.</param>
    /// <param name="umin">The running minimum.</param>
    /// <param name="umax">The running maximum.</param>
    public void GetBoundingProjd(Vector u, Vector orig, ref double umin, ref double umax)
    {
        for (int i = 0; i <= Deg; i++)
        {
            double ut = Ctrl[i].Minus(orig).Dot(u);
            if (ut < umin) umin = ut;
            if (ut > umax) umax = ut;
        }
    }

    /// <summary>Reverses the direction of the curve in place.</summary>
    public void Reverse()
    {
        for (int i = 0; i < (Deg + 1) / 2; i++)
        {
            (Ctrl[i], Ctrl[Deg - i]) = (Ctrl[Deg - i], Ctrl[i]);
            (Weight[i], Weight[Deg - i]) = (Weight[Deg - i], Weight[i]);
        }
    }

    /// <summary>A copy of the curve with the opposite direction.</summary>
    public SBezier Reversed()
    {
        SBezier r = Clone();
        r.Reverse();
        return r;
    }

    /// <summary>Does the curve lie in the plane n.p = d? It does if all control points
    /// do.</summary>
    /// <param name="n">The normal of the plane.</param>
    /// <param name="d">The offset of the plane.</param>
    public bool IsInPlane(Vector n, double d)
    {
        for (int i = 0; i <= Deg; i++)
        {
            if (Math.Abs(Ctrl[i].Dot(n) - d) > Eps.Length) return false;
        }
        return true;
    }

    /// <summary>Is this exactly an arc of a circle about the given axis? If so, returns its
    /// center and radius.</summary>
    /// <param name="axis">The axis of the circle.</param>
    /// <param name="center">The center, if the curve is a circular arc.</param>
    /// <param name="r">The radius, if the curve is a circular arc.</param>
    public bool IsCircle(Vector axis, out Vector center, out double r)
    {
        center = Vector.Zero;
        r = 0;
        if (Deg != 2) return false;

        if (Ctrl[1].DistanceToLine(Ctrl[0], Ctrl[2].Minus(Ctrl[0])) < Eps.Length)
        {
            // Almost a line segment, so a circle of huge radius; don't call it a circle.
            return false;
        }

        Vector t0 = Ctrl[0].Minus(Ctrl[1]), t2 = Ctrl[2].Minus(Ctrl[1]),
               r0 = axis.Cross(t0), r2 = axis.Cross(t2);

        center = Vector.AtIntersectionOfLines(Ctrl[0], Ctrl[0].Plus(r0), Ctrl[2], Ctrl[2].Plus(r2));

        double rd0 = center.Minus(Ctrl[0]).Magnitude(), rd2 = center.Minus(Ctrl[2]).Magnitude();
        if (Math.Abs(rd0 - rd2) > Eps.Length) return false;
        r = rd0;

        Vector u = r0.WithMagnitude(1), v = axis.Cross(u).WithMagnitude(1);
        Point2d c2 = center.Project2d(u, v),
                pa2 = Ctrl[0].Project2d(u, v).Minus(c2),
                pb2 = Ctrl[2].Project2d(u, v).Minus(c2);

        double thetaa = Math.Atan2(pa2.Y, pa2.X),
               thetab = Math.Atan2(pb2.Y, pb2.X),
               dtheta = MathUtil.WrapNot0(thetab - thetaa, 2 * Math.PI);
        if (dtheta > Math.PI)
        {
            // Not possible with a second order Bezier arc; so the points are backwards.
            dtheta = 2 * Math.PI - dtheta;
        }

        return Math.Abs(Weight[1] - Math.Cos(dtheta / 2)) <= Eps.Length;
    }

    /// <summary>Tests whether any weight differs from 1.</summary>
    public bool IsRational()
    {
        for (int i = 0; i <= Deg; i++)
        {
            if (Math.Abs(Weight[i] - 1) > Eps.Length) return true;
        }
        return false;
    }

    /// <summary>Scale, then rotate, then translate.</summary>
    /// <param name="t">The translation.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor.</param>
    /// <returns>A transformed copy.</returns>
    public SBezier TransformedBy(Vector t, Quaternion q, double scale)
    {
        SBezier ret = Clone();
        for (int i = 0; i <= Deg; i++)
        {
            ret.Ctrl[i] = q.Rotate(ret.Ctrl[i].ScaledBy(scale)).Plus(t);
        }
        return ret;
    }

    /// <summary>Apply a perspective projection, computing the new weights so the result
    /// is still exact.</summary>
    /// <param name="u">The camera's right vector.</param>
    /// <param name="v">The camera's up vector.</param>
    /// <param name="n">The camera's out-of-screen vector.</param>
    /// <param name="origin">The center of projection in model coordinates.</param>
    /// <param name="cameraTan">Perspective factor; zero gives an orthographic projection.</param>
    public SBezier InPerspective(Vector u, Vector v, Vector n, Vector origin, double cameraTan)
    {
        Quaternion q = Quaternion.From(u, v).Inverse();
        // we want Q*(p - o) = Q*p - Q*o
        SBezier ret = TransformedBy(q.Rotate(origin).ScaledBy(-1), q, 1.0);
        for (int i = 0; i <= Deg; i++)
        {
            Vector4 ct = Vector4.From(ret.Weight[i], ret.Ctrl[i]);
            // w' = w - z*cameraTan
            ct = new Vector4(ct.W - ct.Z * cameraTan, ct.X, ct.Y, ct.Z);
            ret.Ctrl[i] = ct.PerspectiveProject();
            ret.Weight[i] = ct.W;
        }
        return ret;
    }

    /// <summary>Scales the curve about the origin in place.</summary>
    /// <param name="s">The scale factor.</param>
    public void ScaleSelfBy(double s)
    {
        for (int i = 0; i <= Deg; i++) Ctrl[i] = Ctrl[i].ScaledBy(s);
    }

    /// <summary>Identical degree, control points and weights (two coincident curves may
    /// still compare unequal).</summary>
    /// <param name="b">The other curve.</param>
    public bool Equals(SBezier b)
    {
        if (Deg != b.Deg) return false;
        for (int i = 0; i <= Deg; i++)
        {
            if (!Ctrl[i].Equals(b.Ctrl[i])) return false;
            if (Math.Abs(Weight[i] - b.Weight[i]) > Eps.Length) return false;
        }
        return true;
    }

    /// <summary>Formats the degree, control points and weights.</summary>
    public override string ToString() =>
        $"SBezier(deg={Deg}: {string.Join(", ", Enumerable.Range(0, Deg + 1).Select(i => $"{Ctrl[i]}w{Weight[i]:G4}"))})";
}
