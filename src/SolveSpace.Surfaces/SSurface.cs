using SolveSpace.Geometry;

namespace SolveSpace.Surfaces;

/// <summary>
/// A rational polynomial surface in Bezier form, of degree up to 3 in each direction
/// (src/srf/surface.h, surface.cpp, ratpoly.cpp, raycast.cpp). Untrimmed: (u, v) range
/// over [0, 1] x [0, 1].
/// </summary>
public sealed class SSurface
{
    /// <summary>A general-purpose marker used by algorithms.</summary>
    public int Tag;
    /// <summary>The color given to triangles generated from the surface.</summary>
    public RgbaColor Color;
    /// <summary>The face id given to triangles generated from the surface.</summary>
    public uint Face;

    /// <summary>The degrees in u (DegM) and v (DegN), each 1 to 3.</summary>
    public int DegM, DegN;
    /// <summary>The control points, indexed [i, j] for i in 0..DegM along u and j in 0..DegN along v.</summary>
    public readonly Vector[,] Ctrl = new Vector[4, 4];
    /// <summary>The weights of the control points, indexed like <see cref="Ctrl"/>.</summary>
    public readonly double[,] Weight = new double[4, 4];

    /// <summary>The last (u, v) found by <see cref="ClosestPointTo(Vector, out double, out double, bool)"/>,
    /// tried first next time.</summary>
    public Point2d Cached;

    /// <summary>A deep copy of the surface.</summary>
    public SSurface Clone()
    {
        var s = new SSurface { Tag = Tag, Color = Color, Face = Face, DegM = DegM, DegN = DegN, Cached = Cached };
        Array.Copy(Ctrl, s.Ctrl, 16);
        Array.Copy(Weight, s.Weight, 16);
        return s;
    }

    // ---- Construction ----------------------------------------------------------------

    /// <summary>The curve swept from translation t0 to translation t1.</summary>
    /// <param name="sb">The curve; it becomes the u direction of the surface.</param>
    /// <param name="t0">The translation of the curve at v = 0.</param>
    /// <param name="t1">The translation of the curve at v = 1.</param>
    public static SSurface FromExtrusionOf(SBezier sb, Vector t0, Vector t1)
    {
        var ret = new SSurface { DegM = sb.Deg, DegN = 1 };
        for (int i = 0; i <= ret.DegM; i++)
        {
            ret.Ctrl[i, 0] = sb.Ctrl[i].Plus(t0);
            ret.Weight[i, 0] = sb.Weight[i];
            ret.Ctrl[i, 1] = sb.Ctrl[i].Plus(t1);
            ret.Weight[i, 1] = sb.Weight[i];
        }
        return ret;
    }

    /// <summary>
    /// The curve revolved about the axis through <paramref name="pt"/> from angle thetas to
    /// thetaf (less than 180 degrees apart), while moving from dists to distf along the axis
    /// (a helix if they differ). Rows of a plain revolution are exact arcs.
    /// </summary>
    /// <param name="sb">The curve; it becomes the u direction of the surface.</param>
    /// <param name="pt">A point on the axis.</param>
    /// <param name="axis">The direction of the axis, a unit vector.</param>
    /// <param name="thetas">The start angle in radians, at v = 0.</param>
    /// <param name="thetaf">The end angle in radians, at v = 1.</param>
    /// <param name="dists">The axial offset at the start angle.</param>
    /// <param name="distf">The axial offset at the end angle.</param>
    public static SSurface FromRevolutionOf(SBezier sb, Vector pt, Vector axis, double thetas,
                                            double thetaf, double dists = 0, double distf = 0)
    {
        var ret = new SSurface { DegM = sb.Deg };
        // A helical sweep gets cubic rows so its height can follow the angle closely.
        ret.DegN = dists == distf ? 2 : 3;

        double dtheta = Math.Abs(MathUtil.WrapSymmetric(thetaf - thetas, 2 * Math.PI));
        double w = Math.Cos(dtheta / 2);
        double wc = (1 + 2 * w) / 3;
        // Place the inner control points of the helix so the slope at each end matches.
        double halfAngle = dtheta / 2;
        double axial = (halfAngle == 0 ? 1 : Math.Sin(halfAngle) / halfAngle) / (1 + 2 * w);

        for (int i = 0; i <= ret.DegM; i++)
        {
            Vector p = sb.Ctrl[i];
            Vector ps = p.RotatedAbout(pt, axis, thetas), pf = p.RotatedAbout(pt, axis, thetaf);

            // The middle control point is at the intersection of the tangents at ps and pf.
            Vector mid = ps.Plus(pf).ScaledBy(0.5);
            Vector c = ps.ClosestPointOnLine(pt, axis);
            Vector ct = mid.Minus(c).ScaledBy(1 / (w * w)).Plus(c);

            // Degenerate revolution of a point on the axis.
            if (ret.DegN == 2 && ps.Equals(pf))
            {
                ps = c;
                ct = c;
                pf = c;
            }
            ret.Ctrl[i, 0] = ps.Plus(axis.ScaledBy(dists));
            ret.Weight[i, 0] = sb.Weight[i];
            if (ret.DegN == 2)
            {
                ret.Ctrl[i, 1] = ct.Plus(axis.ScaledBy((dists + distf) / 2));
                ret.Ctrl[i, 2] = pf.Plus(axis.ScaledBy(distf));
                ret.Weight[i, 1] = sb.Weight[i] * w;
                ret.Weight[i, 2] = sb.Weight[i];
            }
            else
            {
                // Elevate the circular arc in homogeneous coordinates, then set the two
                // axial coordinates.
                Vector c1 = ps.Plus(ct.ScaledBy(2 * w)).ScaledBy(1 / (1 + 2 * w));
                Vector c2 = pf.Plus(ct.ScaledBy(2 * w)).ScaledBy(1 / (1 + 2 * w));
                ret.Ctrl[i, 1] = c1.Plus(axis.ScaledBy(dists + axial * (distf - dists)));
                ret.Ctrl[i, 2] = c2.Plus(axis.ScaledBy(distf - axial * (distf - dists)));
                ret.Ctrl[i, 3] = pf.Plus(axis.ScaledBy(distf));
                ret.Weight[i, 1] = ret.Weight[i, 2] = sb.Weight[i] * wc;
                ret.Weight[i, 3] = sb.Weight[i];
            }
        }
        return ret;
    }

    /// <summary>The plane through pt spanned by u and v. As in SolveSpace, the surface
    /// parameter u runs along the vector v and the parameter v along the vector u, so
    /// PointAt(s, t) = pt + t*u + s*v.</summary>
    /// <param name="pt">The corner of the patch at (0, 0).</param>
    /// <param name="u">The edge vector reached by the v parameter.</param>
    /// <param name="v">The edge vector reached by the u parameter.</param>
    public static SSurface FromPlane(Vector pt, Vector u, Vector v)
    {
        var ret = new SSurface { DegM = 1, DegN = 1 };
        ret.Weight[0, 0] = ret.Weight[0, 1] = ret.Weight[1, 0] = ret.Weight[1, 1] = 1;
        ret.Ctrl[0, 0] = pt;
        ret.Ctrl[0, 1] = pt.Plus(u);
        ret.Ctrl[1, 0] = pt.Plus(v);
        ret.Ctrl[1, 1] = pt.Plus(v).Plus(u);
        return ret;
    }

    /// <summary>Scale, rotate, then translate. A negative scale mirrors, so the surface is
    /// reversed to keep its normal pointing out.</summary>
    /// <param name="a">The source surface.</param>
    /// <param name="t">The translation, applied last.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor, applied first; negative to mirror.</param>
    public static SSurface FromTransformationOf(SSurface a, Vector t, Quaternion q, double scale)
    {
        SSurface ret = a.Clone();
        for (int i = 0; i <= 3; i++)
        {
            for (int j = 0; j <= 3; j++)
            {
                ret.Ctrl[i, j] = q.Rotate(a.Ctrl[i, j].ScaledBy(scale)).Plus(t);
            }
        }
        if (scale < 0) ret.Reverse();
        return ret;
    }

    /// <summary>If this is a surface of extrusion, the curve it was extruded from and the
    /// direction.</summary>
    /// <param name="of">The curve at v = 0, if this is an extrusion.</param>
    /// <param name="along">The extrusion vector from v = 0 to v = 1.</param>
    public bool IsExtrusion(out SBezier? of, out Vector along)
    {
        of = null;
        along = Vector.Zero;
        if (DegN != 1) return false;

        Vector dir = Ctrl[0, 1].Minus(Ctrl[0, 0]);
        for (int i = 0; i <= DegM; i++)
        {
            if (Math.Abs(Weight[i, 1] - Weight[i, 0]) < Eps.Length &&
                Ctrl[i, 1].Minus(Ctrl[i, 0]).Equals(dir)) continue;
            return false;
        }

        // yes, we are a surface of extrusion; copy the original curve and return
        of = new SBezier { Deg = DegM };
        for (int i = 0; i <= DegM; i++)
        {
            of.Weight[i] = Weight[i, 0];
            of.Ctrl[i] = Ctrl[i, 0];
        }
        along = dir;
        return true;
    }

    /// <summary>
    /// Tests whether this is an extrusion of an exact circular arc, i.e. a piece of a
    /// cylinder.
    /// </summary>
    /// <param name="axis">The extrusion vector, along the cylinder axis.</param>
    /// <param name="center">The center of the arc at v = 0.</param>
    /// <param name="r">The radius.</param>
    /// <param name="start">The start point of the arc at v = 0.</param>
    /// <param name="finish">The end point of the arc at v = 0.</param>
    public bool IsCylinder(out Vector axis, out Vector center, out double r, out Vector start, out Vector finish)
    {
        center = start = finish = Vector.Zero;
        r = 0;
        if (!IsExtrusion(out SBezier? sb, out axis) || sb == null) return false;
        if (!sb.IsCircle(axis, out center, out r)) return false;
        start = sb.Ctrl[0];
        finish = sb.Ctrl[2];
        return true;
    }

    // ---- Evaluation ------------------------------------------------------------------

    /// <summary>The point on the surface at (u, v) = (puv.X, puv.Y).</summary>
    public Vector PointAt(Point2d puv) => PointAt(puv.X, puv.Y);

    /// <summary>The point on the surface at (u, v).</summary>
    /// <param name="u">The first parameter, 0 to 1.</param>
    /// <param name="v">The second parameter, 0 to 1.</param>
    public Vector PointAt(double u, double v)
    {
        Vector num = Vector.Zero;
        double den = 0;
        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                double bi = Bernstein.Value(i, DegM, u), bj = Bernstein.Value(j, DegN, v);
                num = num.Plus(Ctrl[i, j].ScaledBy(bi * bj * Weight[i, j]));
                den += Weight[i, j] * bi * bj;
            }
        }
        return num.ScaledBy(1.0 / den);
    }

    /// <summary>The partial derivatives with respect to u and v.</summary>
    /// <remarks>
    /// Where a tangent vanishes (e.g. at the pole of a surface of revolution), it is
    /// evaluated a little way towards the middle of the patch instead.
    /// </remarks>
    /// <param name="u">The first parameter.</param>
    /// <param name="v">The second parameter.</param>
    /// <param name="tu">The derivative with respect to u.</param>
    /// <param name="tv">The derivative with respect to v.</param>
    /// <param name="retry">Whether to retry nearby at a singularity.</param>
    public void TangentsAt(double u, double v, out Vector tu, out Vector tv, bool retry = true)
    {
        Vector num = Vector.Zero, numU = Vector.Zero, numV = Vector.Zero;
        double den = 0, denU = 0, denV = 0;

        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                double bi = Bernstein.Value(i, DegM, u), bj = Bernstein.Value(j, DegN, v),
                       bip = Bernstein.Derivative(i, DegM, u), bjp = Bernstein.Derivative(j, DegN, v);

                num = num.Plus(Ctrl[i, j].ScaledBy(bi * bj * Weight[i, j]));
                den += Weight[i, j] * bi * bj;

                numU = numU.Plus(Ctrl[i, j].ScaledBy(bip * bj * Weight[i, j]));
                denU += Weight[i, j] * bip * bj;

                numV = numV.Plus(Ctrl[i, j].ScaledBy(bi * bjp * Weight[i, j]));
                denV += Weight[i, j] * bi * bjp;
            }
        }
        // quotient rule; f(t) = n(t)/d(t), so f' = (n'*d - n*d')/(d^2)
        tu = numU.ScaledBy(den).Minus(num.ScaledBy(denU)).ScaledBy(1.0 / (den * den));
        tv = numV.ScaledBy(den).Minus(num.ScaledBy(denV)).ScaledBy(1.0 / (den * den));

        // Tangent is zero at singularities like the north pole. Move away a bit and retry.
        if (retry && tv.Equals(Vector.Zero)) TangentsAt(u + (0.5 - u) * 0.00001, v, out tu, out tv, false);
        if (retry && tu.Equals(Vector.Zero)) TangentsAt(u, v + (0.5 - v) * 0.00001, out tu, out tv, false);
    }

    /// <summary>Unnormalized normal, tu x tv.</summary>
    /// <param name="u">The first parameter.</param>
    /// <param name="v">The second parameter.</param>
    public Vector NormalAt(double u, double v)
    {
        TangentsAt(u, v, out Vector tu, out Vector tv);
        return tu.Cross(tv);
    }

    /// <summary>Unnormalized normal at (u, v) = (puv.X, puv.Y).</summary>
    public Vector NormalAt(Point2d puv) => NormalAt(puv.X, puv.Y);

    /// <summary>Exact second partial derivatives of the rational surface.</summary>
    /// <param name="u">The first parameter.</param>
    /// <param name="v">The second parameter.</param>
    /// <param name="suu">∂²S/∂u².</param>
    /// <param name="suv">∂²S/∂u∂v.</param>
    /// <param name="svv">∂²S/∂v².</param>
    public void SecondDerivativesAt(double u, double v, out Vector suu, out Vector suv, out Vector svv)
    {
        Vector n = Vector.Zero, nU = Vector.Zero, nV = Vector.Zero,
               nUU = Vector.Zero, nUV = Vector.Zero, nVV = Vector.Zero;
        double d = 0, dU = 0, dV = 0, dUU = 0, dUV = 0, dVV = 0;

        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                double bi = Bernstein.Value(i, DegM, u), bip = Bernstein.Derivative(i, DegM, u),
                       bipp = Bernstein.SecondDerivative(i, DegM, u),
                       bj = Bernstein.Value(j, DegN, v), bjp = Bernstein.Derivative(j, DegN, v),
                       bjpp = Bernstein.SecondDerivative(j, DegN, v);
                double w = Weight[i, j];
                Vector p = Ctrl[i, j];

                n = n.Plus(p.ScaledBy(w * bi * bj));
                nU = nU.Plus(p.ScaledBy(w * bip * bj));
                nV = nV.Plus(p.ScaledBy(w * bi * bjp));
                nUU = nUU.Plus(p.ScaledBy(w * bipp * bj));
                nUV = nUV.Plus(p.ScaledBy(w * bip * bjp));
                nVV = nVV.Plus(p.ScaledBy(w * bi * bjpp));

                d += w * bi * bj;
                dU += w * bip * bj;
                dV += w * bi * bjp;
                dUU += w * bipp * bj;
                dUV += w * bip * bjp;
                dVV += w * bi * bjpp;
            }
        }

        Vector s = n.ScaledBy(1.0 / d),
               sU = nU.Minus(s.ScaledBy(dU)).ScaledBy(1.0 / d),
               sV = nV.Minus(s.ScaledBy(dV)).ScaledBy(1.0 / d);

        suu = nUU.Minus(sU.ScaledBy(2 * dU)).Minus(s.ScaledBy(dUU)).ScaledBy(1.0 / d);
        suv = nUV.Minus(sV.ScaledBy(dU)).Minus(sU.ScaledBy(dV)).Minus(s.ScaledBy(dUV)).ScaledBy(1.0 / d);
        svv = nVV.Minus(sV.ScaledBy(2 * dV)).Minus(s.ScaledBy(dVV)).ScaledBy(1.0 / d);
    }

    /// <summary>
    /// The second fundamental form at (u, v) in the orthonormal tangent basis e1, e2: the
    /// curvature in unit direction c*e1 + s*e2 is h11*c*c + 2*h12*c*s + h22*s*s, positive
    /// where the surface curves toward <see cref="NormalAt(double, double)"/>.
    /// </summary>
    /// <param name="u">The first parameter.</param>
    /// <param name="v">The second parameter.</param>
    /// <param name="e1">The first unit tangent basis vector.</param>
    /// <param name="e2">The second unit tangent basis vector, perpendicular to <paramref name="e1"/>.</param>
    public (double h11, double h12, double h22) CurvatureFormAt(double u, double v, Vector e1, Vector e2)
    {
        TangentsAt(u, v, out Vector tu, out Vector tv);
        SecondDerivativesAt(u, v, out Vector suu, out Vector suv, out Vector svv);
        Vector n = tu.Cross(tv).WithMagnitude(1);

        double L = suu.Dot(n), M = suv.Dot(n), N = svv.Dot(n);

        double a = tu.Dot(e1), b = tv.Dot(e1), c = tu.Dot(e2), d = tv.Dot(e2);
        double det = a * d - b * c;
        double ji11 = d / det, ji12 = -b / det, ji21 = -c / det, ji22 = a / det;

        double p11 = L * ji11 + M * ji21, p12 = L * ji12 + M * ji22,
               p21 = M * ji11 + N * ji21, p22 = M * ji12 + N * ji22;
        return (ji11 * p11 + ji21 * p21, ji11 * p12 + ji21 * p22, ji12 * p12 + ji22 * p22);
    }

    // ---- Newton's methods ------------------------------------------------------------

    /// <summary>The (u, v) of the point on the surface closest to <paramref name="p"/>.</summary>
    /// <param name="p">The point to project.</param>
    /// <param name="mustConverge">If <see langword="false"/>, fewer Newton iterations are made.</param>
    public Point2d ClosestPointTo(Vector p, bool mustConverge = true)
    {
        ClosestPointTo(p, out double u, out double v, mustConverge);
        return new Point2d(u, v);
    }

    /// <summary>The (u, v) of the point on the surface closest to p.</summary>
    /// <param name="p">The point to project.</param>
    /// <param name="u">The first parameter of the closest point.</param>
    /// <param name="v">The second parameter of the closest point.</param>
    /// <param name="mustConverge">If <see langword="false"/>, fewer Newton iterations are made and <see cref="Cached"/> is not tried first.</param>
    public void ClosestPointTo(Vector p, out double u, out double v, bool mustConverge = true)
    {
        // When control points are coincident the derivative goes to zero there, so treat
        // the corners specially; this also gives a consistent (u, v).
        if (p.Equals(Ctrl[0, 0])) { u = 0; v = 0; return; }
        if (p.Equals(Ctrl[DegM, 0])) { u = 1; v = 0; return; }
        if (p.Equals(Ctrl[DegM, DegN])) { u = 1; v = 1; return; }
        if (p.Equals(Ctrl[0, DegN])) { u = 0; v = 1; return; }

        // And planes are trivial, so don't waste time iterating over those.
        if (DegM == 1 && DegN == 1)
        {
            Vector orig = Ctrl[0, 0], bu = Ctrl[1, 0].Minus(orig), bv = Ctrl[0, 1].Minus(orig);
            if (Ctrl[1, 1].Equals(orig.Plus(bu).Plus(bv)))
            {
                Vector n = bu.Cross(bv);
                Vector ty = n.Cross(bu).ScaledBy(1.0 / bu.MagSquared());
                Vector tx = bv.Cross(n).ScaledBy(1.0 / bv.MagSquared());
                Vector dp = p.Minus(orig);
                u = dp.Dot(bu) / tx.MagSquared();
                v = dp.Dot(bv) / ty.MagSquared();
                return;
            }
        }

        // Try whatever the previous guess was; good when projecting successive nearby points.
        if (mustConverge)
        {
            double ut = Cached.X, vt = Cached.Y;
            if (ClosestPointNewton(p, ref ut, ref vt, mustConverge))
            {
                Cached = new Point2d(ut, vt);
                u = ut;
                v = vt;
                return;
            }
        }

        // Search for a reasonable initial guess
        u = v = 0;
        double minDist = Eps.VeryPositive;
        int res = Math.Max(DegM, DegN) == 2 ? 7 : 20;
        for (int i = 0; i < res; i++)
        {
            for (int j = 0; j < res; j++)
            {
                double tryu = (i + 0.5) / res, tryv = (j + 0.5) / res;
                double d = PointAt(tryu, tryv).Minus(p).Magnitude();
                if (d < minDist)
                {
                    u = tryu;
                    v = tryv;
                    minDist = d;
                }
            }
        }

        if (ClosestPointNewton(p, ref u, ref v, mustConverge))
        {
            Cached = new Point2d(u, v);
            return;
        }

        // If we failed to converge, then at least don't return NaN.
        if (MathUtil.IsUnreasonable(u) || MathUtil.IsUnreasonable(v)) u = v = 0;
    }

    /// <summary>Refine (u, v) by Newton iteration on the projection of p into the tangent
    /// plane; clamps to the unit square.</summary>
    /// <param name="p">The point to project.</param>
    /// <param name="u">On entry, the initial guess; on exit, the refined value.</param>
    /// <param name="v">On entry, the initial guess; on exit, the refined value.</param>
    /// <param name="mustConverge">If <see langword="false"/>, a fixed few iterations are made and convergence is not tested.</param>
    /// <returns><see langword="true"/> if the point converged onto <paramref name="p"/>.</returns>
    public bool ClosestPointNewton(Vector p, ref double u, ref double v, bool mustConverge = true)
    {
        for (int i = 0; i < (mustConverge ? 25 : 5); i++)
        {
            Vector p0 = PointAt(u, v);
            if (mustConverge && p0.Equals(p, Eps.Ratpoly)) return true;

            TangentsAt(u, v, out Vector tu, out Vector tv);
            Vector n = tu.Cross(tv);
            // since tu and tv may not be orthogonal, use y in place of v.
            Vector ty = n.Cross(tu).ScaledBy(1.0 / tu.MagSquared());
            Vector tx = tv.Cross(n).ScaledBy(1.0 / tv.MagSquared());

            Vector dp = p.Minus(p0);
            u += dp.Dot(tx) / tx.MagSquared();
            v += dp.Dot(ty) / ty.MagSquared();

            u = Math.Clamp(u, 0.0, 1.0);
            v = Math.Clamp(v, 0.0, 1.0);
        }
        return false;
    }

    /// <summary>Intersect the line through p0 and p1 with the surface, refining the initial
    /// guess (u, v) by Newton's method; tries the nearest edge if that fails.</summary>
    /// <param name="p0">A point on the line.</param>
    /// <param name="p1">Another point on the line.</param>
    /// <param name="u">On entry, the initial guess; on success, the intersection.</param>
    /// <param name="v">On entry, the initial guess; on success, the intersection.</param>
    /// <returns><see langword="true"/> if an intersection was found.</returns>
    public bool PointIntersectingLine(Vector p0, Vector p1, ref double u, ref double v)
    {
        for (int i = 0; i < 20; i++)
        {
            Vector p = PointAt(u, v);
            TangentsAt(u, v, out Vector tu, out Vector tv);

            Vector n = tu.Cross(tv).WithMagnitude(1);
            double d = p.Dot(n);

            Vector pi = Vector.AtIntersectionOfPlaneAndLine(n, d, p0, p1, out bool parallel);
            if (parallel) break;

            // Check for convergence - success exits
            if (pi.Equals(p, Eps.Ratpoly)) return true;

            n = tu.Cross(tv);
            Vector ty = n.Cross(tu).ScaledBy(1.0 / tu.MagSquared());
            Vector tx = tv.Cross(n).ScaledBy(1.0 / tv.MagSquared());

            Vector dp = pi.Minus(p);
            u += dp.Dot(tx) / tx.MagSquared();
            v += dp.Dot(ty) / ty.MagSquared();
        }
        // Let's try the edge of the surface against the line before giving up
        return EdgeCurveIntersection(ref u, ref v, SBezier.From(p0, p1));
    }

    private SBezier EdgeCurve(bool alongU, int index)
    {
        var edge = new SBezier();
        if (alongU)
        {
            // fixed u = index (0 or DegM): a curve in v
            for (int n = 0; n < 4; n++) { edge.Ctrl[n] = Ctrl[index, n]; edge.Weight[n] = Weight[index, n]; }
            edge.Deg = DegN;
        }
        else
        {
            for (int n = 0; n < 4; n++) { edge.Ctrl[n] = Ctrl[n, index]; edge.Weight[n] = Weight[n, index]; }
            edge.Deg = DegM;
        }
        return edge;
    }

    /// <summary>Intersect the curve with the edge of the surface nearest (u, v). Curves are
    /// often tangent to a surface where they meet it at its edge.</summary>
    /// <param name="u">On entry, a point near the edge; on success, the intersection.</param>
    /// <param name="v">On entry, a point near the edge; on success, the intersection.</param>
    /// <param name="curve">The curve.</param>
    /// <returns><see langword="true"/> if the curve crosses that edge transversally.</returns>
    public bool EdgeCurveIntersection(ref double u, ref double v, SBezier curve)
    {
        Vector p = PointAt(u, v);
        if (Math.Abs(u - 0.5) > Math.Abs(v - 0.5))
        {
            // u is closer to 0 or 1 than v
            SBezier edge = EdgeCurve(true, u < 0.5 ? 0 : DegM);
            if (edge.PointOnNonparallelCurve(curve, ref p))
            {
                v = edge.ClosestPointTo(p);
                u = u < 0.5 ? 0.0 : 1.0;
                return true;
            }
        }
        else
        {
            SBezier edge = EdgeCurve(false, v < 0.5 ? 0 : DegN);
            if (edge.PointOnNonparallelCurve(curve, ref p))
            {
                u = edge.ClosestPointTo(p);
                v = v < 0.5 ? 0.0 : 1.0;
                return true;
            }
        }
        return false;
    }

    /// <summary>A point on both this surface and <paramref name="srf2"/>, near p.</summary>
    /// <param name="srf2">The other surface.</param>
    /// <param name="p">The starting point.</param>
    public Vector ClosestPointOnThisAndSurface(SSurface srf2, Vector p)
    {
        SSurface[] srf = { this, srf2 };
        var puv = new Point2d[2];
        for (int j = 0; j < 2; j++) puv[j] = srf[j].ClosestPointTo(p, false);

        for (int i = 0; i < 10; i++)
        {
            var tu = new Vector[2]; var tv = new Vector[2]; var cp = new Vector[2];
            var n = new Vector[2]; var d = new double[2];
            for (int j = 0; j < 2; j++)
            {
                srf[j].TangentsAt(puv[j].X, puv[j].Y, out tu[j], out tv[j]);
                cp[j] = srf[j].PointAt(puv[j]);
                n[j] = tu[j].Cross(tv[j]).WithMagnitude(1);
                d[j] = n[j].Dot(cp[j]);
            }

            if (cp[0].Equals(cp[1], Eps.Ratpoly)) break;

            Vector p0 = Vector.AtIntersectionOfPlanes(n[0], d[0], n[1], d[1]);
            Vector dp = n[0].Cross(n[1]);
            Vector pc = p.ClosestPointOnLine(p0, dp);

            for (int j = 0; j < 2; j++)
            {
                Vector nn = tu[j].Cross(tv[j]);
                Vector ty = nn.Cross(tu[j]).ScaledBy(1.0 / tu[j].MagSquared());
                Vector tx = tv[j].Cross(nn).ScaledBy(1.0 / tv[j].MagSquared());
                Vector dc = pc.Minus(cp[j]);
                puv[j] = new Point2d(puv[j].X + dc.Dot(tx) / tx.MagSquared(),
                                     puv[j].Y + dc.Dot(ty) / ty.MagSquared());
            }
        }
        // If this converged, then the two points are actually equal.
        return srf[0].PointAt(puv[0]).Plus(srf[1].PointAt(puv[1])).ScaledBy(0.5);
    }

    /// <summary>Refine (u, v) on this surface to a point common to all three surfaces.</summary>
    /// <param name="s1">The second surface.</param>
    /// <param name="s2">The third surface.</param>
    /// <param name="up">On entry, the initial guess on this surface; on success, the result.</param>
    /// <param name="vp">On entry, the initial guess on this surface; on success, the result.</param>
    /// <returns><see langword="true"/> if the iteration converged.</returns>
    public bool PointOnSurfaces(SSurface s1, SSurface s2, ref double up, ref double vp)
    {
        double[] u = { up, 0, 0 }, v = { vp, 0, 0 };
        SSurface[] srf = { this, s1, s2 };

        Vector p0 = PointAt(u[0], v[0]);
        srf[1].ClosestPointTo(p0, out u[1], out v[1], false);
        srf[2].ClosestPointTo(p0, out u[2], out v[2], false);

        for (int i = 0; i < 20; i++)
        {
            var p = new Vector[3]; var tu = new Vector[3]; var tv = new Vector[3];
            var n = new Vector[3]; var d = new double[3];
            for (int j = 0; j < 3; j++)
            {
                p[j] = srf[j].PointAt(u[j], v[j]);
                srf[j].TangentsAt(u[j], v[j], out tu[j], out tv[j]);
                n[j] = tu[j].Cross(tv[j]).WithMagnitude(1);
                d[j] = n[j].Dot(p[j]);
            }

            // If a = b and b = c, then does a = c? No, it doesn't.
            if (p[0].Equals(p[1], Eps.Ratpoly) && p[1].Equals(p[2], Eps.Ratpoly) &&
                p[2].Equals(p[0], Eps.Ratpoly))
            {
                up = u[0];
                vp = v[0];
                return true;
            }

            Vector pi = Vector.AtIntersectionOfPlanes(n[0], d[0], n[1], d[1], n[2], d[2], out bool parallel);
            if (parallel) pi = p[0].Plus(p[1]).Plus(p[2]).ScaledBy(1.0 / 3.0);

            for (int j = 0; j < 3; j++)
            {
                Vector nn = tu[j].Cross(tv[j]);
                Vector ty = nn.Cross(tu[j]).ScaledBy(1.0 / tu[j].MagSquared());
                Vector tx = tv[j].Cross(nn).ScaledBy(1.0 / tv[j].MagSquared());
                Vector dp = pi.Minus(p[j]);
                u[j] += dp.Dot(tx) / tx.MagSquared();
                v[j] += dp.Dot(ty) / ty.MagSquared();
            }
        }
        return false;
    }

    /// <summary>Refine (u, v) to where the curve meets this surface.</summary>
    /// <param name="curve">The curve.</param>
    /// <param name="up">On entry, the initial guess; on success, the result.</param>
    /// <param name="vp">On entry, the initial guess; on success, the result.</param>
    /// <returns><see langword="true"/> if the iteration converged.</returns>
    public bool PointOnCurve(SBezier curve, ref double up, ref double vp)
    {
        double u = up, v = vp;
        Vector ps0 = PointAt(u, v);
        double tCurve = Math.Clamp(curve.ClosestPointTo(ps0, false), 0.0, 1.0);

        for (int i = 0; i < 30; i++)
        {
            Vector ps = PointAt(u, v);
            TangentsAt(u, v, out Vector tu, out Vector tv);
            Vector n = tu.Cross(tv).WithMagnitude(1);

            Vector pc = curve.PointAt(tCurve), tc = curve.TangentAt(tCurve);

            if (ps.Equals(pc, Eps.Ratpoly))
            {
                // Where the curve is nearly tangent to the surface, converging leaves us far
                // from the intersection along the curve; intersect with the edge instead.
                if (Math.Abs(tc.WithMagnitude(1).Dot(n)) < Eps.Ratpoly / Eps.Length)
                {
                    double ue = u, ve = v;
                    if (EdgeCurveIntersection(ref ue, ref ve, curve.Clone()) &&
                        PointAt(ue, ve).Minus(ps).Magnitude() < Tolerances.ChordTolMm)
                    {
                        u = ue;
                        v = ve;
                    }
                }
                up = u;
                vp = v;
                return true;
            }

            // pi is where the curve tangent line intersects the surface tangent plane
            Vector pi;
            double d = tc.Dot(n);
            if (Math.Abs(d) < 1e-10) pi = pc.Plus(ps).ScaledBy(0.5);
            else pi = pc.Minus(tc.ScaledBy(pc.Minus(ps).Dot(n) / d));

            Vector nn = tu.Cross(tv);
            Vector ty = nn.Cross(tu).ScaledBy(1.0 / tu.MagSquared());
            Vector tx = tv.Cross(nn).ScaledBy(1.0 / tv.MagSquared());
            Vector dp = pi.Minus(ps);
            u += dp.Dot(tx) / tx.MagSquared();
            v += dp.Dot(ty) / ty.MagSquared();

            tCurve = Math.Clamp(tCurve + pi.Minus(pc).Dot(tc) / tc.MagSquared(), 0.0, 1.0);
        }
        return false;
    }

    // ---- Bounding and subdivision ----------------------------------------------------

    /// <summary>The bounding box of the control points, which contains the surface.</summary>
    /// <param name="ptMax">The maximum corner.</param>
    /// <param name="ptMin">The minimum corner.</param>
    public void GetAxisAlignedBounding(out Vector ptMax, out Vector ptMin)
    {
        ptMax = new Vector(Eps.VeryNegative, Eps.VeryNegative, Eps.VeryNegative);
        ptMin = new Vector(Eps.VeryPositive, Eps.VeryPositive, Eps.VeryPositive);
        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                (ptMax, ptMin) = Vector.MakeMaxMin(Ctrl[i, j], ptMax, ptMin);
            }
        }
    }

    /// <summary>A quick rejection test: <see langword="true"/> only if the line (or segment) surely misses the control-point bounding box.</summary>
    /// <param name="a">The first point of the line.</param>
    /// <param name="b">The second point of the line.</param>
    /// <param name="asSegment">If <see langword="true"/>, only the segment from a to b is tested.</param>
    public bool LineEntirelyOutsideBbox(Vector a, Vector b, bool asSegment)
    {
        GetAxisAlignedBounding(out Vector amax, out Vector amin);
        if (!Vector.BoundingBoxIntersectsLine(amax, amin, a, b, asSegment))
        {
            // The segment could miss the bbox's faces but lie entirely within it.
            if (a.OutsideAndNotOn(amax, amin) && b.OutsideAndNotOn(amax, amin)) return true;
        }
        return false;
    }

    /// <summary>The largest distance of a control point from the plane through three
    /// well-separated control points: zero for a plane.</summary>
    public double DepartureFromCoplanar()
    {
        int ia = 0, ja = 0, ib = 0, jb = 0, ic = 0, jc = 0;
        double best = Eps.VeryNegative;
        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                if (i == ia && j == ja) continue;
                double dist = Ctrl[i, j].Minus(Ctrl[ia, ja]).Magnitude();
                if (dist > best) { best = dist; ib = i; jb = j; }
            }
        }
        best = Eps.VeryNegative;
        for (int i = 0; i <= DegM; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                if ((i == ia && j == ja) || (i == ib && j == jb)) continue;
                double mag = Ctrl[ia, ja].Minus(Ctrl[ib, jb]).Cross(Ctrl[ia, ja].Minus(Ctrl[i, j])).Magnitude();
                if (mag > best) { best = mag; ic = i; jc = j; }
            }
        }

        Vector n = Ctrl[ia, ja].Minus(Ctrl[ib, jb]).Cross(Ctrl[ia, ja].Minus(Ctrl[ic, jc])).WithMagnitude(1);
        double d = Ctrl[ia, ja].Dot(n);

        double farthest = Eps.VeryNegative;
        for (int i = 0; i <= DegM; i++)
            for (int j = 0; j <= DegN; j++)
                farthest = Math.Max(farthest, Math.Abs(n.Dot(Ctrl[i, j]) - d));
        return farthest;
    }

    private void WeightControlPoints()
    {
        for (int i = 0; i <= DegM; i++)
            for (int j = 0; j <= DegN; j++)
                Ctrl[i, j] = Ctrl[i, j].ScaledBy(Weight[i, j]);
    }

    private void UnWeightControlPoints()
    {
        for (int i = 0; i <= DegM; i++)
            for (int j = 0; j <= DegN; j++)
                Ctrl[i, j] = Ctrl[i, j].ScaledBy(1.0 / Weight[i, j]);
    }

    private void CopyRowOrCol(bool row, int thisIj, SSurface src, int srcIj)
    {
        if (row)
        {
            for (int j = 0; j <= DegN; j++)
            {
                Ctrl[thisIj, j] = src.Ctrl[srcIj, j];
                Weight[thisIj, j] = src.Weight[srcIj, j];
            }
        }
        else
        {
            for (int i = 0; i <= DegM; i++)
            {
                Ctrl[i, thisIj] = src.Ctrl[i, srcIj];
                Weight[i, thisIj] = src.Weight[i, srcIj];
            }
        }
    }

    private void BlendRowOrCol(bool row, int thisIj, SSurface a, int aIj, SSurface b, int bIj)
    {
        if (row)
        {
            for (int j = 0; j <= DegN; j++)
            {
                Ctrl[thisIj, j] = a.Ctrl[aIj, j].Plus(b.Ctrl[bIj, j]).ScaledBy(0.5);
                Weight[thisIj, j] = (a.Weight[aIj, j] + b.Weight[bIj, j]) / 2;
            }
        }
        else
        {
            for (int i = 0; i <= DegM; i++)
            {
                Ctrl[i, thisIj] = a.Ctrl[i, aIj].Plus(b.Ctrl[i, bIj]).ScaledBy(0.5);
                Weight[i, thisIj] = (a.Weight[i, aIj] + b.Weight[i, bIj]) / 2;
            }
        }
    }

    /// <summary>Split at u = 1/2 (or v = 1/2) by de Casteljau's algorithm in projective
    /// space.</summary>
    /// <param name="byU">Split at u = 1/2 if <see langword="true"/>, else at v = 1/2.</param>
    /// <returns>The two halves, each reparameterized to the unit square.</returns>
    /// <exception cref="InvalidOperationException">The degree is not 1, 2 or 3.</exception>
    public (SSurface sa, SSurface sb) SplitInHalf(bool byU)
    {
        var sa = new SSurface { DegM = DegM, DegN = DegN };
        var sb = new SSurface { DegM = DegM, DegN = DegN };

        SSurface st = Clone();
        st.WeightControlPoints();

        switch (byU ? DegM : DegN)
        {
            case 1:
                sa.CopyRowOrCol(byU, 0, st, 0);
                sb.CopyRowOrCol(byU, 1, st, 1);
                sa.BlendRowOrCol(byU, 1, st, 0, st, 1);
                sb.BlendRowOrCol(byU, 0, st, 0, st, 1);
                break;

            case 2:
                sa.CopyRowOrCol(byU, 0, st, 0);
                sb.CopyRowOrCol(byU, 2, st, 2);
                sa.BlendRowOrCol(byU, 1, st, 0, st, 1);
                sb.BlendRowOrCol(byU, 1, st, 1, st, 2);
                sa.BlendRowOrCol(byU, 2, sa, 1, sb, 1);
                sb.BlendRowOrCol(byU, 0, sa, 1, sb, 1);
                break;

            case 3:
                sa.CopyRowOrCol(byU, 0, st, 0);
                sb.CopyRowOrCol(byU, 3, st, 3);
                sa.BlendRowOrCol(byU, 1, st, 0, st, 1);
                sb.BlendRowOrCol(byU, 2, st, 2, st, 3);
                st.BlendRowOrCol(byU, 0, st, 1, st, 2); // use row/col 0 as scratch
                sa.BlendRowOrCol(byU, 2, sa, 1, st, 0);
                sb.BlendRowOrCol(byU, 1, sb, 2, st, 0);
                sa.BlendRowOrCol(byU, 3, sa, 2, sb, 1);
                sb.BlendRowOrCol(byU, 0, sa, 2, sb, 1);
                break;

            default:
                throw new InvalidOperationException("Unexpected degree of spline");
        }

        sa.UnWeightControlPoints();
        sb.UnWeightControlPoints();
        return (sa, sb);
    }

    // ---- Ray casting -----------------------------------------------------------------

    /// <summary>
    /// All (u, v) where the line through a and b (or just the segment) meets the untrimmed
    /// surface: subdivide while the line may hit the bounding box, then refine by Newton's
    /// method once the piece is nearly flat.
    /// </summary>
    /// <param name="a">The first point of the line.</param>
    /// <param name="b">The second point of the line.</param>
    /// <param name="asSegment">If <see langword="true"/>, only the segment from a to b is intersected.</param>
    /// <returns>The distinct intersection points, as (u, v).</returns>
    public List<Point2d> AllPointsIntersectingUntrimmed(Vector a, Vector b, bool asSegment = false)
    {
        var l = new List<Point2d>();
        int cnt = 0, level = 0;
        AllPointsIntersectingUntrimmed(a, b, ref cnt, ref level, l, asSegment, this);

        // The pieces overlap at their edges, so the same point can be found twice.
        var unique = new List<Point2d>();
        foreach (Point2d p in l)
        {
            Vector pp = PointAt(p);
            if (!unique.Any(q => PointAt(q).Equals(pp))) unique.Add(p);
        }
        return unique;
    }

    private void AllPointsIntersectingUntrimmed(Vector a, Vector b, ref int cnt, ref int level,
                                                List<Point2d> l, bool asSegment, SSurface sorig)
    {
        if (LineEntirelyOutsideBbox(a, b, asSegment)) return;
        if (cnt > 2000) return; // too many subdivisions
        cnt++;

        if (DepartureFromCoplanar() < 0.2 * Tolerances.ChordTolMm)
        {
            Vector p = Ctrl[0, 0].Plus(Ctrl[0, DegN]).Plus(Ctrl[DegM, 0]).Plus(Ctrl[DegM, DegN]).ScaledBy(0.25);
            sorig.ClosestPointTo(p, out double u, out double v, false);
            if (sorig.PointIntersectingLine(a, b, ref u, ref v) &&
                u >= -Eps.Length && u <= 1 + Eps.Length && v >= -Eps.Length && v <= 1 + Eps.Length)
            {
                if (!asSegment || sorig.PointAt(u, v).OnLineSegment(a, b)) l.Add(new Point2d(u, v));
            }
            return;
        }

        // But the surface is big, so split it, alternating by u and v
        var (surf0, surf1) = SplitInHalf((level & 1) == 0);
        int nextLevel = level + 1;
        level = nextLevel;
        surf0.AllPointsIntersectingUntrimmed(a, b, ref cnt, ref level, l, asSegment, sorig);
        level = nextLevel;
        surf1.AllPointsIntersectingUntrimmed(a, b, ref cnt, ref level, l, asSegment, sorig);
    }

    // ---- Misc --------------------------------------------------------------------------

    /// <summary>Is the surface a plane coincident with n.p = d?</summary>
    /// <param name="n">The unit normal of the plane.</param>
    /// <param name="d">The offset of the plane.</param>
    public bool CoincidentWithPlane(Vector n, double d)
    {
        if (DegM != 1 || DegN != 1) return false;
        if (Math.Abs(n.Dot(Ctrl[0, 0]) - d) > Eps.Length) return false;
        if (Math.Abs(n.Dot(Ctrl[0, 1]) - d) > Eps.Length) return false;
        if (Math.Abs(n.Dot(Ctrl[1, 0]) - d) > Eps.Length) return false;
        if (Math.Abs(n.Dot(Ctrl[1, 1]) - d) > Eps.Length) return false;
        return true;
    }

    /// <summary>Flip the normal by reversing the u direction.</summary>
    public void Reverse()
    {
        for (int i = 0; i < (DegM + 1) / 2; i++)
        {
            for (int j = 0; j <= DegN; j++)
            {
                (Ctrl[i, j], Ctrl[DegM - i, j]) = (Ctrl[DegM - i, j], Ctrl[i, j]);
                (Weight[i, j], Weight[DegM - i, j]) = (Weight[DegM - i, j], Weight[i, j]);
            }
        }
    }

    /// <summary>Scales the surface about the origin in place.</summary>
    /// <param name="s">The scale factor.</param>
    public void ScaleSelfBy(double s)
    {
        for (int i = 0; i <= DegM; i++)
            for (int j = 0; j <= DegN; j++)
                Ctrl[i, j] = Ctrl[i, j].ScaledBy(s);
    }

    /// <summary>How far the chord between two uv points strays from the surface.</summary>
    /// <param name="a">The first point, with x and y holding (u, v).</param>
    /// <param name="b">The second point, with x and y holding (u, v).</param>
    /// <returns>The largest distance, sampled at 1/4, 1/2 and 3/4 of the edge.</returns>
    public double ChordToleranceForEdge(Vector a, Vector b)
    {
        Vector aS = PointAt(a.X, a.Y), bS = PointAt(b.X, b.Y);
        double worst = Eps.VeryNegative;
        for (int i = 1; i <= 3; i++)
        {
            Vector p = a.Plus(b.Minus(a).ScaledBy(i / 4.0));
            Vector ps = aS.Plus(bS.Minus(aS).ScaledBy(i / 4.0));
            worst = Math.Max(worst, PointAt(p.X, p.Y).Minus(ps).MagSquared());
        }
        return Math.Sqrt(worst);
    }

    /// <summary>The point at (u, v), or at (v, u) if <paramref name="swapped"/>.</summary>
    public Vector PointAtMaybeSwapped(double u, double v, bool swapped) =>
        swapped ? PointAt(v, u) : PointAt(u, v);

    /// <summary>The unit normal at (u, v), or at (v, u) if <paramref name="swapped"/>; it is the same either way.</summary>
    public Vector NormalAtMaybeSwapped(double u, double v, bool swapped)
    {
        Vector du, dv;
        if (swapped) TangentsAt(v, u, out dv, out du);
        else TangentsAt(u, v, out du, out dv);
        return du.Cross(dv).WithMagnitude(1.0);
    }

    /// <summary>
    /// Adaptive grid lines between vs and vf (in v, or u if swapped) so that the surface
    /// strays from its chords by less than the chord tolerance and does not twist too much.
    /// Appends the end of each interval to <paramref name="l"/>.
    /// </summary>
    /// <param name="l">The list to append to.</param>
    /// <param name="vs">The start of the interval.</param>
    /// <param name="vf">The end of the interval.</param>
    /// <param name="swapped">If <see langword="true"/>, grid lines are placed in u instead of v.</param>
    /// <param name="depth">The current recursion depth.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    public void MakeTriangulationGridInto(List<double> l, double vs, double vf, bool swapped,
                                          int depth = 0, double chordTol = 0)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        double worst = 0, worstTwist = 1.0;
        int degm = swapped ? DegN : DegM;
        for (int i = 0; i <= 3; i++)
        {
            double u = i / 3.0;
            Vector ps = PointAtMaybeSwapped(u, vs, swapped), pf = PointAtMaybeSwapped(u, vf, swapped);
            double vm1 = (2 * vs + vf) / 3, vm2 = (vs + 2 * vf) / 3;
            Vector pm1 = PointAtMaybeSwapped(u, vm1, swapped), pm2 = PointAtMaybeSwapped(u, vm2, swapped);

            // 0.999 is about 2.5 degrees of twist over the middle 1/3 span.
            double twist = 1.0;
            if (degm == 1)
            {
                twist = NormalAtMaybeSwapped(u, vm1, swapped).Dot(NormalAtMaybeSwapped(u, vm2, swapped));
            }
            worstTwist = Math.Min(worstTwist, twist);

            worst = Math.Max(worst, pm1.DistanceToLine(ps, pf.Minus(ps)));
            worst = Math.Max(worst, pm2.DistanceToLine(ps, pf.Minus(ps)));
        }

        double step = 1.0 / Tolerances.MaxSegments;
        if (((vf - vs) < step || worst < chordTol) && (worstTwist > 0.999 || depth > 3))
        {
            l.Add(vf);
        }
        else
        {
            MakeTriangulationGridInto(l, vs, (vs + vf) / 2, swapped, depth + 1, chordTol);
            MakeTriangulationGridInto(l, (vs + vf) / 2, vf, swapped, depth + 1, chordTol);
        }
    }

    /// <summary>Formats the degrees of the surface.</summary>
    public override string ToString() => $"SSurface(degm={DegM}, degn={DegN})";
}
