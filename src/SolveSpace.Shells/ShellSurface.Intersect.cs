using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Shells;

// Intersection of two surfaces, to get some curves: either an exact special case (e.g., two
// planes make a line), or numerically by marching (surfinter.cpp).
public sealed partial class ShellSurface
{
    /// <summary>
    /// Add the exact curve sb, where this surface (of agnstA) meets srfB (of agnstB), to the
    /// curves of <paramref name="into"/>, split against both shells. If an identical curve is
    /// already there, follow its pwl exactly.
    /// </summary>
    /// <param name="sb">The exact intersection curve.</param>
    /// <param name="srfB">The other surface.</param>
    /// <param name="agnstA">The shell this surface belongs to.</param>
    /// <param name="agnstB">The shell <paramref name="srfB"/> belongs to.</param>
    /// <param name="into">The shell that receives the new curve.</param>
    public void AddExactIntersectionCurve(SBezier sb, ShellSurface srfB, SShell agnstA, SShell agnstB, SShell into)
    {
        // Keep the order of (surfA, surfB): surfA is rewritten from A, surfB from B.
        var sc = new SCurve { SurfA = H, SurfB = srfB.H, Exact = sb.Clone(), IsExact = true };

        SBezier sbrev = sb.Reversed();
        SCurve? existing = null;
        bool backwards = false;
        foreach (SCurve se in into.Curves)
        {
            if (!se.IsExact) continue;
            if (sb.Equals(se.Exact))
            {
                existing = se;
                break;
            }
            if (sbrev.Equals(se.Exact))
            {
                existing = se;
                backwards = true;
                break;
            }
        }

        SCurve split;
        if (existing != null)
        {
            sc.Pts.AddRange(existing.Pts);
            if (backwards) sc.Pts.Reverse();
            split = sc;
        }
        else
        {
            sc.Pts = SCurve.MakePwl(sb);
            // and split the line where it intersects our existing surfaces
            split = sc.MakeCopySplitAgainst(agnstA, agnstB, this, srfB);
        }

        // If the curve lies entirely outside one of the surfaces, it's fake.
        bool withinA = false, withinB = false;
        const double tol = 0.01;
        foreach (SCurvePt scpt in split.Pts)
        {
            Point2d puv = S.ClosestPointTo(scpt.P);
            if (puv.X > -tol && puv.X < 1 + tol && puv.Y > -tol && puv.Y < 1 + tol) withinA = true;
            puv = srfB.S.ClosestPointTo(scpt.P);
            if (puv.X > -tol && puv.X < 1 + tol && puv.Y > -tol && puv.Y < 1 + tol) withinB = true;
            if (withinA && withinB) break;
        }
        if (!(withinA && withinB)) return;

        if (sb.Start().Equals(sb.Finish())) return; // zero-length edge

        split.Source = CurveSource.Intersection;
        into.Curves.AddAndAssignId(split);
    }

    /// <summary>
    /// Does a vertex p of one of our trim edges lie on srf, within its trim, with the trim
    /// curve crossing srf there (not tangent to it)? dir is the direction of the pwl edge,
    /// used if the curve isn't exact.
    /// </summary>
    private static bool EdgeVertexOnSurface(ShellSurface srf, Vector p, SCurve sc, Vector dir)
    {
        Point2d puv = srf.S.ClosestPointTo(p, mustConverge: false);
        if (!srf.S.PointAt(puv).Equals(p)) return false;

        if (srf.Bsp == null) return false;
        if (srf.Bsp.ClassifyPoint(puv, default, srf.S) == BspClass.Outside) return false;

        if (sc.IsExact)
        {
            double t = sc.Exact.ClosestPointTo(p, mustConverge: false);
            dir = sc.Exact.TangentAt(t);
        }
        Vector n = srf.S.NormalAt(puv);
        // A trim curve tangent to srf here gives no direction in which to march.
        return Math.Abs(n.WithMagnitude(1).Dot(dir.WithMagnitude(1))) >= 1e-3;
    }

    /// <summary>
    /// Where two surfaces are tangent, their curvatures tell which way, if any, curves of
    /// intersection leave. Writing each surface as a height above the common tangent plane,
    /// h = x'Hx/2, they meet where x'(Ha - Hb)x = 0: two lines if that form is indefinite,
    /// and only a point of contact if it's definite. Returns -1 if the surfaces aren't
    /// tangent at p or this doesn't settle it, otherwise the number of directions, put in
    /// rays, in which a curve leaves p into both trimmed surfaces.
    /// </summary>
    private static int TangentRays(ShellSurface srfA, ShellSurface srfB, Vector p, Vector[] rays, SPointList spl)
    {
        Point2d pa = srfA.S.ClosestPointTo(p, mustConverge: false), pb = srfB.S.ClosestPointTo(p, mustConverge: false);
        Vector na = srfA.S.NormalAt(pa).WithMagnitude(1), nb = srfB.S.NormalAt(pb).WithMagnitude(1);
        if (na.Cross(nb).Magnitude() >= Eps.Length) return -1;

        // Both forms in one basis of the common tangent plane, as heights along na.
        Vector e1 = na.Normal(0).WithMagnitude(1), e2 = na.Cross(e1);
        var (a11, a12, a22) = srfA.S.CurvatureFormAt(pa.X, pa.Y, e1, e2);
        var (b11, b12, b22) = srfB.S.CurvatureFormAt(pb.X, pb.Y, e1, e2);
        if (na.Dot(nb) < 0)
        {
            b11 = -b11;
            b12 = -b12;
            b22 = -b22;
        }
        double d11 = a11 - b11, d12 = a12 - b12, d22 = a22 - b22;

        // The eigenvalues of [d11 d12; d12 d22], l1 >= l2.
        double mean = (d11 + d22) / 2, rad = Math.Sqrt((d11 - d22) * (d11 - d22) / 4 + d12 * d12);
        double l1 = mean + rad, l2 = mean - rad;
        double big = Math.Max(Math.Abs(l1), Math.Abs(l2)), small = Math.Min(Math.Abs(l1), Math.Abs(l2));
        if (big < Eps.Length || small < Eps.Length * big) return -1; // nearly singular
        if (l2 > 0 || l1 < 0) return 0; // definite: the surfaces only touch here

        // Indefinite. Take the longer of two forms of the eigenvector for l1.
        double v1x = d12, v1y = l1 - d11;
        if (v1x * v1x + v1y * v1y < (l1 - d22) * (l1 - d22) + d12 * d12)
        {
            v1x = l1 - d22;
            v1y = d12;
        }
        Vector v1 = e1.ScaledBy(v1x).Plus(e2.ScaledBy(v1y)).WithMagnitude(1), v2 = na.Cross(v1);

        // In that basis the form is l1*x*x + l2*y*y, zero where x : y = sqrt(-l2) : +/-sqrt(l1).
        Vector[] lines =
        {
            v1.ScaledBy(Math.Sqrt(-l2)).Plus(v2.ScaledBy(Math.Sqrt(l1))).WithMagnitude(1),
            v1.ScaledBy(Math.Sqrt(-l2)).Minus(v2.ScaledBy(Math.Sqrt(l1))).WithMagnitude(1),
        };

        // Keep the directions that go into both trimmed surfaces; test a little way along,
        // closer than the nearest place a curve may end.
        int n = 0;
        double dist = Tolerances.ChordTolMm;
        foreach (SPoint sp in spl.L)
        {
            double d = sp.P.Minus(p).Magnitude();
            if (d > Eps.Length) dist = Math.Min(dist, d / 4);
        }
        for (int i = 0; i < 4; i++)
        {
            Vector ray = i < 2 ? lines[i] : lines[i - 2].ScaledBy(-1);
            Vector q = p.Plus(ray.ScaledBy(dist));
            bool inside = true;
            foreach (ShellSurface srf in new[] { srfA, srfB })
            {
                if (srf.Bsp == null)
                {
                    inside = false;
                    break;
                }
                Point2d puv = srf.S.ClosestPointTo(q, mustConverge: false);
                if (srf.Bsp.ClassifyPoint(puv, default, srf.S) != BspClass.Inside)
                {
                    inside = false;
                    break;
                }
            }
            if (inside) rays[n++] = ray;
        }
        return n;
    }

    /// <summary>
    /// March along the curve where this surface and b intersect, from start, and stop at the
    /// first of ends that it reaches (other than start itself). From a point of tangency the
    /// first step goes along startv; otherwise startv is the inward normal of the trim edge
    /// the start is on, and the march goes the more inward way. The points are added to pts,
    /// and the end reached is tagged. Returns false if no end was reached.
    /// </summary>
    /// <param name="b">The other surface.</param>
    /// <param name="start">The point to start from.</param>
    /// <param name="startv">The initial direction, or the inward normal of the trim edge at the start.</param>
    /// <param name="fromTangent">Whether <paramref name="start"/> is a point of tangency.</param>
    /// <param name="ends">The points where the march may stop; the one reached gets tag 1.</param>
    /// <param name="pts">The list to add the points of the curve to.</param>
    public bool MarchIntersection(ShellSurface b, Vector start, Vector startv, bool fromTangent,
                                  List<MarchPoint> ends, List<SCurvePt> pts)
    {
        Vector origin = start;
        bool reached = false;

        double maxtol = Tolerances.ChordTolMm;
        int maxsteps = Math.Max(300, Tolerances.MaxSegments * 3);

        // The curve starts at our starting point.
        pts.Add(new SCurvePt(start, true));

        Vector npc = Vector.Zero, prevDir = startv;
        bool fwd = false;
        // Better to start with a too-small step, so that we don't miss features of the curve.
        double step = maxtol;
        for (int a = 0; a < maxsteps; a++)
        {
            Point2d pa = S.ClosestPointTo(start), pb = b.S.ClosestPointTo(start);
            Vector na = S.NormalAt(pa).WithMagnitude(1), nb = b.S.NormalAt(pb).WithMagnitude(1);

            Vector dp;
            if (fromTangent)
            {
                if (a == 0)
                {
                    dp = startv;
                }
                else
                {
                    dp = nb.Cross(na).WithMagnitude(1.0);
                    if (dp.Dot(prevDir) < 0) dp = dp.ScaledBy(-1.0);
                }
            }
            else
            {
                if (a == 0)
                {
                    // We want to march in the more inward direction.
                    fwd = nb.Cross(na).Dot(startv) < 0;
                }
                dp = nb.Cross(na).WithMagnitude(1.0);
                if (!fwd) dp = dp.ScaledBy(-1.0);
            }

            for (int i = 0; i < 20; i++)
            {
                Vector np = start.Plus(dp.ScaledBy(step));
                npc = S.ClosestPointOnThisAndSurface(b.S, np);
                double tol = npc.Minus(np).Magnitude();

                if (tol > maxtol * 0.8) step *= 0.90;
                else step /= 0.90;

                // Meets the chord tolerance, and isn't too fine.
                if (tol < maxtol && tol > maxtol / 2) break;
            }

            // Stop at the first point we reach, other than the one we started from.
            MarchPoint? hit = null;
            foreach (MarchPoint mp in ends)
            {
                if (mp.P.Equals(origin)) continue;
                if (mp.P.OnLineSegment(start, npc, 2 * Tolerances.ChordTolMm))
                {
                    // It must be ahead of us, not off to the side.
                    Vector toP = mp.P.Minus(start);
                    if (toP.Dot(dp) < 0.5 * toP.Magnitude()) continue;
                    hit = mp;
                    break;
                }
            }
            if (hit != null)
            {
                Vector end = hit.P;
                if (hit.Tangent)
                {
                    // Of the curves that leave this point, we came in along the one whose
                    // direction points back at us.
                    Vector back = start.Minus(end);
                    double best = Eps.VeryNegative;
                    foreach (MarchPoint mp in ends)
                    {
                        if (!mp.Tangent || !mp.P.Equals(end)) continue;
                        if (mp.Dir.Dot(back) > best)
                        {
                            best = mp.Dir.Dot(back);
                            hit = mp;
                        }
                    }
                }
                hit.Tag = 1;
                reached = true;
                a = maxsteps;
                npc = end;
            }

            prevDir = npc.Minus(start);
            pts.Add(new SCurvePt(npc, a == maxsteps));
            start = npc;
        }
        return reached;
    }

    /// <summary>
    /// Intersect this surface (of agnstA) with b (of agnstB), adding the curves of
    /// intersection, split against both shells, to <paramref name="into"/>.
    /// </summary>
    /// <param name="b">The other surface.</param>
    /// <param name="agnstA">The shell this surface belongs to.</param>
    /// <param name="agnstB">The shell <paramref name="b"/> belongs to.</param>
    /// <param name="into">The shell that receives the intersection curves.</param>
    public void IntersectAgainst(ShellSurface b, SShell agnstA, SShell agnstB, SShell into)
    {
        S.GetAxisAlignedBounding(out Vector amax, out Vector amin);
        b.S.GetAxisAlignedBounding(out Vector bmax, out Vector bmin);

        // They cannot possibly intersect, no curves to generate
        if (Vector.BoundingBoxesDisjoint(amax, amin, bmax, bmin)) return;

        bool isExtdt = S.IsExtrusion(out SBezier? oft, out Vector alongt),
             isExtdb = b.S.IsExtrusion(out _, out Vector alongb);

        if (IsPlane && b.IsPlane)
        {
            // Plane-plane intersection; it's a line or nothing.
            Vector na = S.NormalAt(0, 0).WithMagnitude(1), nb = b.S.NormalAt(0, 0).WithMagnitude(1);
            double da = na.Dot(S.PointAt(0, 0)), db = nb.Dot(b.S.PointAt(0, 0));

            Vector dl = na.Cross(nb);
            if (dl.Magnitude() < Eps.Length) return; // parallel planes
            dl = dl.WithMagnitude(1);
            Vector p = Vector.AtIntersectionOfPlanes(na, da, nb, db);

            // Trim it to the region 0 <= {u,v} <= 1 for each plane; not strictly necessary,
            // but faster and more robust.
            double tmax = Eps.VeryPositive, tmin = Eps.VeryNegative;
            foreach (ShellSurface s in new[] { this, b })
            {
                s.S.TangentsAt(0, 0, out Vector tu, out Vector tv);
                s.S.ClosestPointTo(p, out double up, out double vp);
                double ud = dl.Dot(tu) / tu.MagSquared(), vd = dl.Dot(tv) / tv.MagSquared();

                // so u = up + t*ud, v = vp + t*vd
                if (ud > Eps.Length)
                {
                    tmin = Math.Max(tmin, -up / ud);
                    tmax = Math.Min(tmax, (1 - up) / ud);
                }
                else if (ud < -Eps.Length)
                {
                    tmax = Math.Min(tmax, -up / ud);
                    tmin = Math.Max(tmin, (1 - up) / ud);
                }
                else if (up < -Eps.Length || up > 1 + Eps.Length)
                {
                    tmax = Eps.VeryNegative; // u is constant, and outside [0, 1]
                }
                if (vd > Eps.Length)
                {
                    tmin = Math.Max(tmin, -vp / vd);
                    tmax = Math.Min(tmax, (1 - vp) / vd);
                }
                else if (vd < -Eps.Length)
                {
                    tmax = Math.Min(tmax, -vp / vd);
                    tmin = Math.Max(tmin, (1 - vp) / vd);
                }
                else if (vp < -Eps.Length || vp > 1 + Eps.Length)
                {
                    tmax = Eps.VeryNegative; // v is constant, and outside [0, 1]
                }
            }

            if (tmax > tmin + Eps.Length)
            {
                SBezier bezier = SBezier.From(p.Plus(dl.ScaledBy(tmin)), p.Plus(dl.ScaledBy(tmax)));
                AddExactIntersectionCurve(bezier, b, agnstA, agnstB, into);
            }
        }
        else if ((IsPlane && isExtdb) || (b.IsPlane && isExtdt))
        {
            // The intersection between a plane and a surface of extrusion
            ShellSurface splane, sext;
            SShell shext;
            if (IsPlane)
            {
                splane = this;
                sext = b;
                shext = agnstB;
            }
            else
            {
                splane = b;
                sext = this;
                shext = agnstA;
            }

            Vector n = splane.S.NormalAt(0, 0).WithMagnitude(1);
            double d = n.Dot(splane.S.PointAt(0, 0));
            sext.S.IsExtrusion(out SBezier? bezier, out Vector along);

            if (Math.Abs(n.Dot(along)) < Eps.Length)
            {
                // Direction of extrusion is parallel to plane; so the intersection is zero or
                // more lines. Intersect a line in the plane, normal to the extrusion, with the
                // surface; each intersection point gives a line.
                Vector pm = sext.S.Ctrl[0, 0].Plus(sext.S.Ctrl[0, 1]).ScaledBy(0.5);
                Vector alu = along.WithMagnitude(1);
                Vector dpv = n.Cross(along).WithMagnitude(1);
                Vector p0 = n.ScaledBy(d).Plus(alu.ScaledBy(pm.Dot(alu)));

                // The extruded curve might be tangent to the plane where it ends on it; the
                // line of intersection is then the trim curve shared with the neighbour
                // there, which lies in the plane. Add such exact curves directly.
                var exacts = new List<SBezier>();
                foreach (SCurve sc in shext.Curves.ToList())
                {
                    if (sc.Source == CurveSource.Intersection) continue;
                    if (!sc.IsExact) continue;
                    if (sc.SurfA != sext.H && sc.SurfB != sext.H) continue;
                    if (splane.ContainsPlaneCurve(sc))
                    {
                        SBezier eb = sc.Exact.Clone();
                        AddExactIntersectionCurve(eb, b, agnstA, agnstB, into);
                        exacts.Add(eb);
                    }
                }

                var inters = new List<SInter>();
                sext.AllPointsIntersecting(p0, p0.Plus(dpv), inters, asSegment: false, trimmed: false, inclTangent: true);

                foreach (SInter si in inters)
                {
                    // Don't add a numerical duplicate of a line already added exactly.
                    bool duplicate = exacts.Any(eb =>
                    {
                        double t = eb.ClosestPointTo(si.P, mustConverge: false);
                        return eb.PointAt(t).Minus(si.P).Magnitude() < Eps.Length;
                    });
                    if (duplicate) continue;

                    Vector al = along.ScaledBy(0.5);
                    AddExactIntersectionCurve(SBezier.From(si.P.Minus(al), si.P.Plus(al)), b, agnstA, agnstB, into);
                }
            }
            else
            {
                // Direction of extrusion is not parallel to plane; so the intersection is the
                // projection of the extruded curve into our plane.
                SBezier proj = bezier!.Clone();
                for (int i = 0; i <= proj.Deg; i++)
                {
                    Vector p0 = proj.Ctrl[i], p1 = p0.Plus(along);
                    proj.Ctrl[i] = Vector.AtIntersectionOfPlaneAndLine(n, d, p0, p1, out _);
                }
                AddExactIntersectionCurve(proj, b, agnstA, agnstB, into);
            }
        }
        else if (isExtdt && isExtdb &&
                 Math.Sqrt(Math.Abs(alongt.Dot(alongb))) >
                 Math.Sqrt(alongt.Magnitude() * alongb.Magnitude()) - Eps.Length)
        {
            // Two surfaces of extrusion along the same axis. So they might intersect along
            // some number of lines parallel to the axis.
            Vector axis = alongt.WithMagnitude(1);

            var inters = new List<SInter>();

            double aAxis0 = S.Ctrl[0, 0].Dot(axis), aAxis1 = S.Ctrl[0, 1].Dot(axis),
                   bAxis0 = b.S.Ctrl[0, 0].Dot(axis), bAxis1 = b.S.Ctrl[0, 1].Dot(axis);
            if (aAxis0 > aAxis1) (aAxis0, aAxis1) = (aAxis1, aAxis0);
            if (bAxis0 > bAxis1) (bAxis0, bAxis1) = (bAxis1, bAxis0);

            double abAxis0 = Math.Max(aAxis0, bAxis0), abAxis1 = Math.Min(aAxis1, bAxis1);
            if (Math.Abs(abAxis0 - abAxis1) < Eps.Length) return; // the line would be zero-length

            Vector axis0 = axis.ScaledBy(abAxis0), axis1 = axis.ScaledBy(abAxis1),
                   axisc = axis0.Plus(axis1).ScaledBy(0.5);

            List<Vector> lv = oft!.MakePwl();
            for (int i = 0; i < lv.Count - 1; i++)
            {
                Vector pa = lv[i], pb = lv[i + 1];
                pa = pa.Minus(axis.ScaledBy(pa.Dot(axis))).Plus(axisc);
                pb = pb.Minus(axis.ScaledBy(pb.Dot(axis))).Plus(axisc);
                b.AllPointsIntersecting(pa, pb, inters, asSegment: true, trimmed: false, inclTangent: false);
            }

            foreach (SInter si in inters)
            {
                Vector p = si.P.Minus(axis.ScaledBy(si.P.Dot(axis)));
                b.S.ClosestPointTo(p, out double ub, out double vb, mustConverge: true);
                SSurface plane = SSurface.FromPlane(p, axis.Normal(0), axis.Normal(1));

                b.S.PointOnSurfaces(S, plane, ref ub, ref vb);
                p = b.S.PointAt(ub, vb);

                AddExactIntersectionCurve(SBezier.From(p.Plus(axis0), p.Plus(axis1)), b, agnstA, agnstB, into);
            }
        }
        else
        {
            if (IsPlane || b.IsPlane)
            {
                // Just one surface is a plane. Trim curves of the other surface that lie in
                // the plane (e.g. cutting a lathe shell on a seam) are exact intersections.
                ShellSurface splane, sext;
                SShell shext;
                if (IsPlane)
                {
                    splane = this;
                    sext = b;
                    shext = agnstB;
                }
                else
                {
                    splane = b;
                    sext = this;
                    shext = agnstA;
                }
                bool foundExact = false;
                foreach (SCurve sc in shext.Curves.ToList())
                {
                    if (sc.Source == CurveSource.Intersection) continue;
                    if (!sc.IsExact) continue;
                    if (sc.SurfA != sext.H && sc.SurfB != sext.H) continue;
                    if (splane.ContainsPlaneCurve(sc))
                    {
                        AddExactIntersectionCurve(sc.Exact.Clone(), b, agnstA, agnstB, into);
                        foundExact = true;
                    }
                }
                // If we found one we don't want the numerical intersection as well, with
                // different PWLs that would fail to assemble.
                if (foundExact) return;
            }

            MarchIntersections(b, agnstA, agnstB, into);
        }
    }

    /// <summary>Intersect numerically, by marching from the points where each surface meets
    /// the trim edges of the other.</summary>
    private void MarchIntersections(ShellSurface b, SShell agnstA, SShell agnstB, SShell into)
    {
        var spl = new SPointList();
        for (int a = 0; a < 2; a++)
        {
            SShell shA = a == 0 ? agnstA : agnstB;
            ShellSurface srfA = a == 0 ? this : b, srfB = a == 0 ? b : this;

            var el = new SEdgeList();
            srfA.MakeEdgesInto(shA, el, MakeAs.Xyz);

            foreach (SEdge se in el.L)
            {
                var lsi = new List<SInter>();
                // Include tangent points; the curve can end where the surfaces are tangent.
                srfB.AllPointsIntersecting(se.A, se.B, lsi, asSegment: true, trimmed: true, inclTangent: true);
                // Find the other surface that this curve trims.
                SCurve sc = shA.Curves.FindById((uint)se.AuxA);

                // Hits at the ends of the segment are skipped, so add the vertices that lie
                // on the other surface.
                if (EdgeVertexOnSurface(srfB, se.A, sc, se.B.Minus(se.A))) lsi.Add(new SInter { P = se.A });
                if (EdgeVertexOnSurface(srfB, se.B, sc, se.B.Minus(se.A))) lsi.Add(new SInter { P = se.B });
                if (lsi.Count == 0) continue;

                uint hother = sc.SurfA == srfA.H ? sc.SurfB : sc.SurfA;
                ShellSurface other = shA.Surfaces.FindById(hother);

                foreach (SInter si in lsi)
                {
                    srfB.S.ClosestPointTo(si.P, out double u, out double v);
                    if (sc.IsExact) srfB.S.PointOnCurve(sc.Exact, ref u, ref v);
                    else srfB.S.PointOnSurfaces(srfA.S, other.S, ref u, ref v);
                    Vector p = srfB.S.PointAt(u, v);
                    if (!spl.ContainsPoint(p))
                    {
                        // We also need the edge normal, so that we know in which direction
                        // to march.
                        srfA.S.ClosestPointTo(p, out u, out v);
                        Vector n = srfA.S.NormalAt(u, v);
                        spl.L.Add(new SPoint(p) { AuxV = n.Cross(se.B.Minus(se.A)).WithMagnitude(1) });
                    }
                }
            }
        }

        // Where the surfaces are tangent, a point turns into one place to start for each
        // direction in which a curve leaves it; or into none, if they only touch there.
        var mpl = new List<MarchPoint>();
        var rays = new Vector[4];
        foreach (SPoint sp in spl.L)
        {
            int nr = TangentRays(this, b, sp.P, rays, spl);
            if (nr < 0) mpl.Add(new MarchPoint { P = sp.P, Dir = sp.AuxV, Tangent = false });
            for (int i = 0; i < nr; i++) mpl.Add(new MarchPoint { P = sp.P, Dir = rays[i], Tangent = true });
        }

        while (mpl.Count >= 2)
        {
            var sc = new SCurve { SurfA = H, SurfB = b.H, IsExact = false, Source = CurveSource.Intersection };

            Vector start = mpl[0].P, startv = mpl[0].Dir;
            bool fromTangent = mpl[0].Tangent;
            foreach (MarchPoint mp in mpl) mp.Tag = 0;
            mpl.RemoveAt(0);

            MarchIntersection(b, start, startv, fromTangent, mpl, sc.Pts);
            mpl.RemoveAll(mp => mp.Tag != 0);

            // And now we split and insert the curve
            SCurve split = sc.MakeCopySplitAgainst(agnstA, agnstB, this, b);
            into.Curves.AddAndAssignId(split);
        }
    }
}
