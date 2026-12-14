using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Shells;

/// <summary>
/// A shell: rational polynomial surfaces, trimmed by curves, assembled into a watertight
/// boundary of a solid (surface.h, shell.cpp). Every curve trims exactly two surfaces, and
/// every surface's normal points out of the solid. Shells are built by extrusion and
/// revolution, and combined by the Boolean operations.
/// </summary>
public sealed partial class SShell
{
    /// <summary>The trim curves, by handle.</summary>
    public IdList<SCurve> Curves { get; } = new();
    /// <summary>The trimmed surfaces, by handle.</summary>
    public IdList<ShellSurface> Surfaces { get; } = new();

    /// <summary>Set by a Boolean if some trim polygon of the result failed to close; the
    /// result is then not watertight.</summary>
    public bool BooleanFailed;

    /// <summary>Dot product tolerance for perpendicular, on the direction cosine; about
    /// 0.001 degrees.</summary>
    public const double DotpTol = 1e-5;

    /// <summary><see langword="true"/> if the shell has no surfaces.</summary>
    public bool IsEmpty => Surfaces.IsEmpty;

    /// <summary>Removes all surfaces and curves.</summary>
    public void Clear()
    {
        Surfaces.Clear();
        Curves.Clear();
    }

    // ---- Construction ------------------------------------------------------------------

    /// <summary>
    /// Assemble closed coplanar curves into a loop set for <see cref="MakeFromExtrusionOf"/>
    /// or <see cref="MakeFromRevolutionOf"/>: holes run opposite to the outer loops, and the
    /// set's normal is that of its outer loops.
    /// </summary>
    /// <param name="curves">The curves; they are copied, not modified.</param>
    /// <param name="chordTol">The chord tolerance used to orient the loops; 0 for the global default.</param>
    /// <exception cref="ArgumentException">The curves do not form closed loops, or there are none.</exception>
    public static SBezierLoopSet LoopSetFrom(SBezierList curves, double chordTol = 0)
    {
        if (chordTol == 0) chordTol = Tolerances.ChordTolMm;
        var sbl = new SBezierList(curves.L.Select(c => c.Clone()));
        SBezierLoopSet sbls = SBezierLoopSet.From(sbl, new SPolygon(), chordTol, out bool allClosed, out SEdge? errorAt);
        if (!allClosed) throw new ArgumentException($"Curves do not form closed loops; open at {errorAt}.");
        if (sbls.L.Count == 0) throw new ArgumentException("No curves.");

        SPolygon poly = sbls.MakePwl(chordTol);
        poly.Normal = poly.ComputeNormal();
        poly.FixContourDirections();
        for (int i = 0; i < poly.L.Count; i++)
        {
            if (poly.L[i].Tag != 0) sbls.L[i].Reverse();
        }

        // The largest contour is an outer one. As in SolveSpace, outer loops run clockwise
        // about the loop set's normal (so the normal points against the extrusion).
        Vector n = poly.Normal.WithMagnitude(1);
        poly = sbls.MakePwl(chordTol);
        SContour outer = poly.L.OrderByDescending(c => Math.Abs(NewellArea(c, n))).First();
        sbls.Normal = NewellArea(outer, n) > 0 ? n.Negated() : n;
        sbls.Point = outer.L[0].P;
        return sbls;
    }

    /// <summary>The area of a closed contour, positive if counter-clockwise about n.</summary>
    private static double NewellArea(SContour c, Vector n)
    {
        Vector s = Vector.Zero;
        for (int i = 0; i + 1 < c.L.Count; i++) s = s.Plus(c.L[i].P.Cross(c.L[i + 1].P));
        return s.Dot(n) / 2;
    }

    /// <summary>
    /// The solid swept by the region within the loops, from translation t0 to t1. Side
    /// surfaces get the face id of their curve's <see cref="SBezier.Entity"/>; the caps get
    /// <paramref name="face0"/> (at t0) and <paramref name="face1"/>.
    /// </summary>
    /// <param name="sbls">The loops, e.g. from <see cref="LoopSetFrom"/>.</param>
    /// <param name="t0">The translation of the first cap.</param>
    /// <param name="t1">The translation of the second cap.</param>
    /// <param name="color">The color of all surfaces.</param>
    /// <param name="face0">The face id of the cap at <paramref name="t0"/>.</param>
    /// <param name="face1">The face id of the cap at <paramref name="t1"/>.</param>
    public void MakeFromExtrusionOf(SBezierLoopSet sbls, Vector t0, Vector t1, RgbaColor color,
                                    uint face0 = 0, uint face1 = 0)
    {
        // Make the extrusion direction consistent with the normal of the sketch.
        if (t0.Minus(t1).Dot(sbls.Normal) < 0)
        {
            (t0, t1) = (t1, t0);
            (face0, face1) = (face1, face0);
        }

        // A coordinate system containing the sketch, and its bounding box in that csys
        Vector n = sbls.Normal.ScaledBy(-1);
        Vector u = n.Normal(0), v = n.Normal(1);
        Vector orig = sbls.Point;
        double umax = Eps.VeryNegative, umin = Eps.VeryPositive;
        sbls.GetBoundingProjd(u, orig, ref umin, ref umax);
        double vmax = Eps.VeryNegative, vmin = Eps.VeryPositive;
        sbls.GetBoundingProjd(v, orig, ref vmin, ref vmax);
        // so that all u and v lie between 0 and 1
        orig = orig.Plus(u.ScaledBy(umin)).Plus(v.ScaledBy(vmin));
        u = u.ScaledBy(umax - umin);
        v = v.ScaledBy(vmax - vmin);

        // The top and bottom surfaces, planes in a translated (and maybe mirrored) csys.
        var s0 = new ShellSurface(SSurface.FromPlane(orig.Plus(t0), u, v)) { Color = color, Face = face0 };
        var s1 = new ShellSurface(SSurface.FromPlane(orig.Plus(t1).Plus(u), u.ScaledBy(-1), v)) { Color = color, Face = face1 };
        uint hs0 = Surfaces.AddAndAssignId(s0), hs1 = Surfaces.AddAndAssignId(s1);

        // For each curve, its surface of extrusion, two translated trim curves, and one trim
        // line; by loops, so that we can assign the lines correctly.
        foreach (SBezierLoop sbl in sbls.L)
        {
            var trimLines = new List<(uint hc, uint hs)>();

            foreach (SBezier sb in sbl.L)
            {
                var ss = new ShellSurface(SSurface.FromExtrusionOf(sb, t0, t1)) { Color = color, Face = sb.Entity };
                uint hsext = Surfaces.AddAndAssignId(ss);

                // Translate the curve by t0 and t1 to produce two trim curves
                uint hc0 = Curves.AddAndAssignId(SCurve.FromExact(sb.TransformedBy(t0, Quaternion.Identity, 1.0), hs0, hsext));
                uint hc1 = Curves.AddAndAssignId(SCurve.FromExact(sb.TransformedBy(t1, Quaternion.Identity, 1.0), hs1, hsext));

                // The translated curves trim the flat top and bottom surfaces,
                s0.Trim.Add(STrimBy.EntireCurve(this, hc0, backwards: false));
                s1.Trim.Add(STrimBy.EntireCurve(this, hc1, backwards: true));
                // and also the surface of extrusion.
                ss.Trim.Add(STrimBy.EntireCurve(this, hc0, backwards: true));
                ss.Trim.Add(STrimBy.EntireCurve(this, hc1, backwards: false));

                // And form the trim line
                Vector pt = sb.Finish();
                uint hl = Curves.AddAndAssignId(SCurve.FromExact(SBezier.From(pt.Plus(t0), pt.Plus(t1))));
                trimLines.Add((hl, hsext));
            }

            for (int i = 0; i < trimLines.Count; i++)
            {
                var tl = trimLines[i];
                var tlp = trimLines[MathUtil.Wrap(i - 1, trimLines.Count)];
                ShellSurface ss = Surfaces.FindById(tl.hs);

                ss.Trim.Add(STrimBy.EntireCurve(this, tl.hc, backwards: true));
                ss.Trim.Add(STrimBy.EntireCurve(this, tlp.hc, backwards: false));

                Curves.FindById(tl.hc).SurfA = ss.H;
                Curves.FindById(tlp.hc).SurfB = ss.H;
            }
        }
    }

    /// <summary>Does the direction of revolution (da, in angle) and translation (dx, along
    /// the axis) end up along the sketch's normal, on the side of the axis where the sketch
    /// is?</summary>
    /// <param name="sbls">The loops.</param>
    /// <param name="pt">A point on the axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="da">The angle of revolution.</param>
    /// <param name="dx">The translation along the axis.</param>
    public static bool CheckNormalAxisRelationship(SBezierLoopSet sbls, Vector pt, Vector axis, double da, double dx)
    {
        // Choose the point farthest from the axis.
        Vector pto = Vector.Zero;
        double md = Eps.VeryNegative;
        foreach (SBezierLoop sbl in sbls.L)
        {
            foreach (SBezier sb in sbl.L)
            {
                for (int i = 0; i <= sb.Deg; i++)
                {
                    double d = sb.Ctrl[i].DistanceToLine(pt, axis);
                    if (d > md)
                    {
                        md = d;
                        pto = sb.Ctrl[i];
                    }
                }
            }
        }
        Vector ptc = pto.ClosestPointOnLine(pt, axis),
               up = axis.Cross(pto.Minus(ptc)).ScaledBy(da),
               vp = up.Plus(axis.ScaledBy(dx));
        return vp.Dot(sbls.Normal) > 0;
    }

    private static bool LineOnAxis(SBezier sb, Vector pt, Vector axis) =>
        sb.Deg == 1 &&
        sb.Ctrl[0].DistanceToLine(pt, axis) < Eps.Length &&
        sb.Ctrl[1].DistanceToLine(pt, axis) < Eps.Length;

    /// <summary>
    /// The solid swept by revolving the region within the loops a full turn about the axis
    /// through pt. The loops lie in a plane through the axis, on one side of it. Surfaces get
    /// the face id of their curve's <see cref="SBezier.Entity"/>.
    /// </summary>
    /// <param name="sbls">The loops, e.g. from <see cref="LoopSetFrom"/>.</param>
    /// <param name="pt">A point on the axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="color">The color of all surfaces.</param>
    public void MakeFromRevolutionOf(SBezierLoopSet sbls, Vector pt, Vector axis, RgbaColor color)
    {
        int i0 = Surfaces.Count; // number of pre-existing surfaces

        if (CheckNormalAxisRelationship(sbls, pt, axis, 1.0, 0.0)) axis = axis.ScaledBy(-1);

        foreach (SBezierLoop sbl in sbls.L)
        {
            var hsl = new List<uint[]>();

            foreach (SBezier sb in sbl.L)
            {
                var revs = new uint[4];
                for (int j = 0; j < 4; j++)
                {
                    // A line on the axis of revolution does not contribute a surface.
                    if (LineOnAxis(sb, pt, axis)) continue;
                    var ss = new ShellSurface(SSurface.FromRevolutionOf(sb, pt, axis, Math.PI / 2 * j, Math.PI / 2 * (j + 1)))
                    {
                        Color = color, Face = sb.Entity,
                    };
                    revs[j] = Surfaces.AddAndAssignId(ss);
                }
                hsl.Add(revs);
            }

            for (int i = 0; i < sbl.L.Count; i++)
            {
                uint[] revs = hsl[i], revsp = hsl[MathUtil.Wrap(i - 1, sbl.L.Count)];
                SBezier sb = sbl.L[i];

                for (int j = 0; j < 4; j++)
                {
                    Quaternion qs = Quaternion.From(axis, Math.PI / 2 * j);
                    // we want Q*(x - p) + p = Q*x + (p - Q*p)
                    Vector ts = pt.Minus(qs.Rotate(pt));

                    // If this input curve generated a surface, trim it with the rotated curve.
                    if (revs[j] != 0)
                    {
                        SCurve sc = SCurve.FromExact(sb.TransformedBy(ts, qs, 1.0), revs[j], revs[MathUtil.Wrap(j - 1, 4)]);
                        uint hcb = Curves.AddAndAssignId(sc);
                        Surfaces.FindById(sc.SurfA).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: true));
                        Surfaces.FindById(sc.SurfB).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: false));
                    }

                    // And if this curve and the one before it both generated surfaces, trim
                    // both by the appropriate circle.
                    if (revs[j] != 0 && revsp[j] != 0)
                    {
                        ShellSurface ss = Surfaces.FindById(revs[j]);
                        SBezier arc = SBezier.From(ss.S.Ctrl[0, 0], ss.S.Ctrl[0, 1], ss.S.Ctrl[0, 2]);
                        arc.Weight[1] = ss.S.Weight[0, 1];
                        SCurve sc = SCurve.FromExact(arc, revs[j], revsp[j]);
                        uint hcc = Curves.AddAndAssignId(sc);
                        Surfaces.FindById(sc.SurfA).Trim.Add(STrimBy.EntireCurve(this, hcc, backwards: false));
                        Surfaces.FindById(sc.SurfB).Trim.Add(STrimBy.EntireCurve(this, hcc, backwards: true));
                    }
                }
            }
        }

        MakeFirstOrderRevolvedSurfaces(pt, axis, i0);
    }

    /// <summary>
    /// The solid swept by revolving the region within the loops about the axis through pt
    /// from angle <paramref name="angles"/> to <paramref name="anglef"/> (radians), while
    /// translating along the axis from <paramref name="dists"/> to <paramref name="distf"/>:
    /// a partial revolution, or a helix. The sketch must not cross the axis.
    /// </summary>
    /// <param name="sbls">The loops, e.g. from <see cref="LoopSetFrom"/>.</param>
    /// <param name="pt">A point on the axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="color">The color of all surfaces.</param>
    /// <param name="angles">The start angle.</param>
    /// <param name="anglef">The end angle.</param>
    /// <param name="dists">The translation along the axis at the start.</param>
    /// <param name="distf">The translation along the axis at the end.</param>
    /// <param name="faceStart">The face id of the cap at the start.</param>
    /// <param name="faceEnd">The face id of the cap at the end.</param>
    public void MakeFromHelicalRevolutionOf(SBezierLoopSet sbls, Vector pt, Vector axis, RgbaColor color,
                                            double angles, double anglef, double dists = 0, double distf = 0,
                                            uint faceStart = 0, uint faceEnd = 0)
    {
        int i0 = Surfaces.Count;
        double dist = distf - dists;
        int sections = (int)(Math.Abs(anglef - angles) / (Math.PI / 2) + 1);
        double wedge = (anglef - angles) / sections;

        if (CheckNormalAxisRelationship(sbls, pt, axis, anglef - angles, distf - dists))
        {
            (angles, anglef) = (anglef, angles);
            (dists, distf) = (distf, dists);
            dist = -dist;
            wedge = -wedge;
            (faceStart, faceEnd) = (faceEnd, faceStart);
        }

        // A coordinate system containing the sketch, and its bounding box in that csys
        Vector n = sbls.Normal.ScaledBy(-1);
        Vector u = n.Normal(0), v = n.Normal(1);
        Vector orig = sbls.Point;
        double umax = Eps.VeryNegative, umin = Eps.VeryPositive;
        sbls.GetBoundingProjd(u, orig, ref umin, ref umax);
        double vmax = Eps.VeryNegative, vmin = Eps.VeryPositive;
        sbls.GetBoundingProjd(v, orig, ref vmin, ref vmax);
        orig = orig.Plus(u.ScaledBy(umin)).Plus(v.ScaledBy(vmin));
        u = u.ScaledBy(umax - umin);
        v = v.ScaledBy(vmax - vmin);

        // The end caps, within a translated and rotated (and maybe mirrored) csys.
        var s0 = new ShellSurface(SSurface.FromPlane(
            orig.RotatedAbout(pt, axis, angles).Plus(axis.ScaledBy(dists)),
            u.RotatedAbout(axis, angles), v.RotatedAbout(axis, angles))) { Color = color, Face = faceStart };
        var s1 = new ShellSurface(SSurface.FromPlane(
            orig.Plus(u).RotatedAbout(pt, axis, anglef).Plus(axis.ScaledBy(distf)),
            u.ScaledBy(-1).RotatedAbout(axis, anglef), v.RotatedAbout(axis, anglef))) { Color = color, Face = faceEnd };
        uint hs0 = Surfaces.AddAndAssignId(s0), hs1 = Surfaces.AddAndAssignId(s1);

        foreach (SBezierLoop sbl in sbls.L)
        {
            var hsl = new List<uint[]>();
            foreach (SBezier sb in sbl.L)
            {
                var revs = new uint[sections];
                for (int j = 0; j < sections; j++)
                {
                    if (dist == 0 && LineOnAxis(sb, pt, axis)) continue;
                    var ss = new ShellSurface(SSurface.FromRevolutionOf(
                        sb, pt, axis, angles + wedge * j, angles + wedge * (j + 1),
                        dists + j * dist / sections, dists + (j + 1) * dist / sections))
                    {
                        Color = color, Face = sb.Entity,
                    };
                    revs[j] = Surfaces.AddAndAssignId(ss);
                }
                hsl.Add(revs);
            }

            for (int i = 0; i < sbl.L.Count; i++)
            {
                uint[] revs = hsl[i], revsp = hsl[MathUtil.Wrap(i - 1, sbl.L.Count)];
                SBezier sb = sbl.L[i];

                // the grid t-values for this entire row of surfaces
                var tValues = new List<double>();
                if (revs[0] != 0)
                {
                    tValues.Add(0.0);
                    Surfaces.FindById(revs[0]).S.MakeTriangulationGridInto(tValues, 0.0, 1.0, swapped: true);
                }

                // one more curve than surfaces
                for (int j = 0; j <= sections; j++)
                {
                    Quaternion qs = Quaternion.From(axis, angles + wedge * j);
                    Vector ts = pt.Minus(qs.Rotate(pt)).Plus(axis.ScaledBy(dists + j * dist / sections));

                    if (revs[0] != 0)
                    {
                        // Trim the surface with this rotated version of the input curve.
                        var sc = new SCurve { IsExact = true, Exact = sb.TransformedBy(ts, qs, 1.0) };
                        for (int x = 0; x < tValues.Count; x++)
                        {
                            sc.Pts.Add(new SCurvePt(sc.Exact.PointAt(tValues[x]), x == 0 || x == tValues.Count - 1));
                        }
                        sc.SurfA = j < sections ? revs[j] : hs1;
                        sc.SurfB = j > 0 ? revs[j - 1] : hs0;

                        uint hcb = Curves.AddAndAssignId(sc);
                        Surfaces.FindById(sc.SurfA).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: true));
                        Surfaces.FindById(sc.SurfB).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: false));
                    }
                    else if (j == 0)
                    {
                        // The curve was on the axis, and is shared by the end caps.
                        SCurve sc = SCurve.FromExact(sb.TransformedBy(ts, qs, 1.0), hs1, hs0);
                        uint hcb = Curves.AddAndAssignId(sc);
                        Surfaces.FindById(sc.SurfA).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: true));
                        Surfaces.FindById(sc.SurfB).Trim.Add(STrimBy.EntireCurve(this, hcb, backwards: false));
                    }

                    // And if this curve and the one before it both generated surfaces, trim
                    // both by the curve along the control points.
                    if (j < sections && revs[j] != 0 && revsp[j] != 0)
                    {
                        ShellSurface ss = Surfaces.FindById(revs[j]);
                        var exact = new SBezier { Deg = ss.S.DegN };
                        for (int k = 0; k <= ss.S.DegN; k++)
                        {
                            exact.Ctrl[k] = ss.S.Ctrl[0, k];
                            exact.Weight[k] = ss.S.Weight[0, k];
                        }
                        double maxDt = exact.Deg > 1 ? 0.125 : 0.5;
                        SCurve sc = SCurve.FromExact(exact, revs[j], revsp[j], maxDt);
                        uint hcc = Curves.AddAndAssignId(sc);
                        Surfaces.FindById(sc.SurfA).Trim.Add(STrimBy.EntireCurve(this, hcc, backwards: false));
                        Surfaces.FindById(sc.SurfB).Trim.Add(STrimBy.EntireCurve(this, hcc, backwards: true));
                    }
                }
            }
        }

        if (dist == 0) MakeFirstOrderRevolvedSurfaces(pt, axis, i0);
    }

    /// <summary>Rewrite revolved lines that make planes as degree (1, 1), and those that make
    /// cylinders as surfaces of extrusion, so the special cases recognize them.</summary>
    /// <param name="pt">A point on the axis of revolution.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="i0">The index of the first surface to examine; earlier ones are left alone.</param>
    public void MakeFirstOrderRevolvedSurfaces(Vector pt, Vector axis, int i0)
    {
        for (int i = i0; i < Surfaces.Count; i++)
        {
            SSurface srf = Surfaces[i].S;
            if (srf.DegM != 1 || srf.DegN != 2) continue;

            // close start, far start, far finish
            Vector cs, fs, ff;
            double d0 = srf.Ctrl[0, 0].DistanceToLine(pt, axis), d1 = srf.Ctrl[1, 0].DistanceToLine(pt, axis);
            if (d0 > d1)
            {
                cs = srf.Ctrl[1, 0];
                fs = srf.Ctrl[0, 0];
                ff = srf.Ctrl[0, 2];
            }
            else
            {
                cs = srf.Ctrl[0, 0];
                fs = srf.Ctrl[1, 0];
                ff = srf.Ctrl[1, 2];
            }

            // origin close, origin far
            Vector oc = cs.ClosestPointOnLine(pt, axis), of = fs.ClosestPointOnLine(pt, axis);

            if (oc.Equals(of))
            {
                // This is a plane, not a (non-degenerate) cone.
                Vector oldn = srf.NormalAt(0.5, 0.5);
                Vector u = fs.Minus(of);
                Vector v = axis.Cross(u).WithMagnitude(1);
                double vm = ff.Minus(of).Dot(v);
                v = v.ScaledBy(vm);

                srf.DegM = 1;
                srf.DegN = 1;
                srf.Ctrl[0, 0] = of;
                srf.Ctrl[0, 1] = of.Plus(u);
                srf.Ctrl[1, 0] = of.Plus(v);
                srf.Ctrl[1, 1] = of.Plus(u).Plus(v);
                srf.Weight[0, 0] = srf.Weight[0, 1] = srf.Weight[1, 0] = srf.Weight[1, 1] = 1;

                if (oldn.Dot(srf.NormalAt(0.5, 0.5)) < 0)
                {
                    (srf.Ctrl[0, 0], srf.Ctrl[1, 0]) = (srf.Ctrl[1, 0], srf.Ctrl[0, 0]);
                    (srf.Ctrl[0, 1], srf.Ctrl[1, 1]) = (srf.Ctrl[1, 1], srf.Ctrl[0, 1]);
                }
                continue;
            }

            if (Math.Abs(d0 - d1) < Eps.Length)
            {
                // This is a cylinder; transpose it to be recognized as a surface of
                // extrusion. Transposing flips the normal, so reverse u to flip it back.
                SSurface sn = srf.Clone();
                sn.DegM = 2;
                sn.DegN = 1;
                for (int dm = 0; dm <= 1; dm++)
                {
                    for (int dn = 0; dn <= 2; dn++)
                    {
                        sn.Ctrl[dn, dm] = srf.Ctrl[1 - dm, dn];
                        sn.Weight[dn, dm] = srf.Weight[1 - dm, dn];
                    }
                }
                Surfaces[i].S = sn;
            }
        }
    }

    /// <summary>Copies the surfaces and curves of <paramref name="a"/> into this shell, keeping their handles.</summary>
    /// <param name="a">The shell to copy; not this one.</param>
    /// <exception cref="ArgumentException"><paramref name="a"/> is this shell.</exception>
    public void MakeFromCopyOf(SShell a)
    {
        if (a == this) throw new ArgumentException("Can't make from copy of self");
        MakeFromTransformationOf(a, Vector.Zero, Quaternion.Identity, 1.0);
    }

    /// <summary>A copy of a, scaled, rotated and translated; handles are kept.</summary>
    /// <param name="a">The source shell.</param>
    /// <param name="t">The translation, applied last.</param>
    /// <param name="q">The rotation.</param>
    /// <param name="scale">The scale factor, applied first; negative to mirror.</param>
    public void MakeFromTransformationOf(SShell a, Vector t, Quaternion q, double scale)
    {
        BooleanFailed = false;
        foreach (ShellSurface s in a.Surfaces) Surfaces.Add(ShellSurface.FromTransformationOf(s, t, q, scale, includingTrims: true));
        foreach (SCurve c in a.Curves) Curves.Add(SCurve.FromTransformationOf(c, t, q, scale));
    }

    /// <summary>
    /// Copy the surfaces and curves of two shells into this one, without looking for
    /// intersections: if they interfere, the result is self-intersecting. Much faster than a
    /// union.
    /// </summary>
    /// <param name="a">The first shell.</param>
    /// <param name="b">The second shell.</param>
    public void MakeFromAssemblyOf(SShell a, SShell b)
    {
        BooleanFailed = false;

        // First copy all the curves, noting where each came from, with new handles.
        for (int i = 0; i < 2; i++)
        {
            SShell ab = i == 0 ? a : b;
            foreach (SCurve c in ab.Curves)
            {
                SCurve cn = SCurve.FromTransformationOf(c, Vector.Zero, Quaternion.Identity, 1.0);
                cn.Source = i == 0 ? CurveSource.A : CurveSource.B;
                // surfA and surfB are wrong now; they're fixed once the surfaces have handles.
                c.NewH = Curves.AddAndAssignId(cn);
            }
        }

        // Likewise the surfaces, with their trims rewritten to the new curve handles.
        for (int i = 0; i < 2; i++)
        {
            SShell ab = i == 0 ? a : b;
            foreach (ShellSurface s in ab.Surfaces)
            {
                ShellSurface sn = ShellSurface.FromTransformationOf(s, Vector.Zero, Quaternion.Identity, 1.0, includingTrims: true);
                foreach (STrimBy stb in sn.Trim) stb.Curve = ab.Curves.FindById(stb.Curve).NewH;
                s.NewH = Surfaces.AddAndAssignId(sn);
            }
        }

        RewriteSurfaceHandlesForCurves(a, b);
    }

    // ---- Output ----------------------------------------------------------------------------

    /// <summary>Triangulate every surface. Returns false if some surface failed.</summary>
    /// <param name="sm">The mesh to add the triangles to.</param>
    public bool TriangulateInto(SMesh sm)
    {
        bool ok = true;
        foreach (ShellSurface s in Surfaces)
        {
            if (!s.TriangulateInto(this, sm)) ok = false;
        }
        return ok;
    }

    /// <summary>A triangle mesh of the shell, with outward normals.</summary>
    public SMesh ToMesh()
    {
        var m = new SMesh();
        TriangulateInto(m);
        return m;
    }

    /// <summary>All the trim edges, in xyz.</summary>
    /// <param name="sel">The list to append the edges to.</param>
    public void MakeEdgesInto(SEdgeList sel)
    {
        foreach (ShellSurface s in Surfaces) s.MakeEdgesInto(this, sel, MakeAs.Xyz);
    }

    /// <summary>The trims of the planar faces in the plane n.p = d (a section view).</summary>
    /// <param name="n">The unit normal of the plane.</param>
    /// <param name="d">The offset of the plane.</param>
    /// <param name="sel">The list for piecewise linear edges, or <see langword="null"/>.</param>
    /// <param name="sbl">The list for exact curves, or <see langword="null"/>.</param>
    public void MakeSectionEdgesInto(Vector n, double d, SEdgeList? sel, List<SBezier>? sbl)
    {
        foreach (ShellSurface s in Surfaces)
        {
            if (s.S.CoincidentWithPlane(n, d)) s.MakeSectionEdgesInto(this, sel, sbl);
        }
    }

    /// <summary>Formats the number of surfaces and curves.</summary>
    public override string ToString() => $"SShell({Surfaces.Count} surfaces, {Curves.Count} curves)";
}
