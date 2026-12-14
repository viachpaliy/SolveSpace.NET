using SolveSpace.Geometry;
using SolveSpace.Sketch;
using SolveSpace.Surfaces;

namespace SolveSpace.Shells;

// Boolean union, difference and intersection of two shells (boolean.cpp), classification of
// edges against a shell (raycast.cpp), and merging of coincident faces (merge.cpp).
public sealed partial class SShell
{
    // ---- Convenience -------------------------------------------------------------------------

    /// <summary>a ∪ b, as a new shell.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <param name="mergeCoincident">Whether to merge coplanar faces and remove empty surfaces afterwards.</param>
    public static SShell Union(SShell a, SShell b, bool mergeCoincident = true) => Combine(a, b, CombineAs.Union, mergeCoincident);

    /// <summary>a − b, as a new shell.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The operand to subtract.</param>
    /// <param name="mergeCoincident">Whether to merge coplanar faces and remove empty surfaces afterwards.</param>
    public static SShell Difference(SShell a, SShell b, bool mergeCoincident = true) => Combine(a, b, CombineAs.Difference, mergeCoincident);

    /// <summary>a ∩ b, as a new shell.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <param name="mergeCoincident">Whether to merge coplanar faces and remove empty surfaces afterwards.</param>
    public static SShell Intersection(SShell a, SShell b, bool mergeCoincident = true) => Combine(a, b, CombineAs.Intersection, mergeCoincident);

    /// <summary>Combine two shells; then merge coincident planar faces of the result, as
    /// SolveSpace does after each Boolean, and drop the surfaces left with no trims.</summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <param name="type">The operation.</param>
    /// <param name="mergeCoincident">Whether to merge coplanar faces and remove empty surfaces afterwards.</param>
    /// <returns>A new shell; check <see cref="BooleanFailed"/>.</returns>
    public static SShell Combine(SShell a, SShell b, CombineAs type, bool mergeCoincident = true)
    {
        var r = new SShell();
        r.MakeFromBoolean(a, b, type);
        if (mergeCoincident) r.MergeCoincidentSurfaces();
        r.RemoveEmptySurfaces();
        return r;
    }

    /// <summary>Remove the curves that no trim uses, and then the surfaces that have no trims
    /// (nothing of them is left, e.g. where two solids met face to face) and that no curve
    /// refers to.</summary>
    public void RemoveEmptySurfaces()
    {
        var usedCurves = new HashSet<uint>(Surfaces.SelectMany(s => s.Trim.Select(t => t.Curve)));
        Curves.RemoveAll(c => !usedCurves.Contains(c.H));
        var usedSurfaces = new HashSet<uint>(Curves.SelectMany(c => new[] { c.SurfA, c.SurfB }));
        Surfaces.RemoveAll(s => s.Trim.Count == 0 && !usedSurfaces.Contains(s.H));
    }

    /// <summary>Makes this (empty) shell a ∪ b, without merging faces afterwards.</summary>
    public void MakeFromUnionOf(SShell a, SShell b) => MakeFromBoolean(a, b, CombineAs.Union);
    /// <summary>Makes this (empty) shell a − b, without merging faces afterwards.</summary>
    public void MakeFromDifferenceOf(SShell a, SShell b) => MakeFromBoolean(a, b, CombineAs.Difference);
    /// <summary>Makes this (empty) shell a ∩ b, without merging faces afterwards.</summary>
    public void MakeFromIntersectionOf(SShell a, SShell b) => MakeFromBoolean(a, b, CombineAs.Intersection);

    // ---- The Boolean -----------------------------------------------------------------------

    /// <summary>
    /// Make this (empty) shell a op b. The operands are not changed, except for the scratch
    /// data of their surfaces and curves (BSPs, edges, new handles).
    /// </summary>
    /// <param name="a">The first operand.</param>
    /// <param name="b">The second operand.</param>
    /// <param name="type">The operation.</param>
    public void MakeFromBoolean(SShell a, SShell b, CombineAs type)
    {
        if (a == this || b == this) throw new ArgumentException("The result must be a different shell.");
        BooleanFailed = false;

        a.MakeClassifyingBsps(null);
        b.MakeClassifyingBsps(null);

        // Copy over all the original curves, split so that a piecewise linear segment never
        // crosses a surface from the other shell.
        a.CopyCurvesSplitAgainst(opA: true, b, this);
        b.CopyCurvesSplitAgainst(opA: false, a, this);

        // Generate the intersection curves of each surface in A against all those in B.
        a.MakeIntersectionCurvesAgainst(b, this);

        foreach (SCurve sc in Curves)
        {
            sc.RemoveShortSegments(sc.GetSurfaceA(a, b), sc.GetSurfaceB(a, b));
        }

        // Remake the classifying BSPs with the split (and short-segment-removed) curves
        a.CleanupAfterBoolean();
        b.CleanupAfterBoolean();
        a.MakeClassifyingBsps(this);
        b.MakeClassifyingBsps(this);

        // Then trim and copy the surfaces
        a.CopySurfacesTrimAgainst(a, b, this, type);
        b.CopySurfacesTrimAgainst(a, b, this, type);

        // Now that the surfaces have their new handles, rewrite the curves to use them.
        RewriteSurfaceHandlesForCurves(a, b);

        a.CleanupAfterBoolean();
        b.CleanupAfterBoolean();
    }

    private void CopyCurvesSplitAgainst(bool opA, SShell agnst, SShell into)
    {
        foreach (SCurve sc in Curves)
        {
            SCurve scn = sc.MakeCopySplitAgainst(agnst, null, Surfaces.FindById(sc.SurfA), Surfaces.FindById(sc.SurfB));
            scn.Source = opA ? CurveSource.A : CurveSource.B;
            // Note the new handle, so that we can rewrite the trims.
            sc.NewH = into.Curves.AddAndAssignId(scn);
        }
    }

    private void CopySurfacesTrimAgainst(SShell sha, SShell shb, SShell into, CombineAs type)
    {
        var ssn = Surfaces.Select(ss => ss.MakeCopyTrimAgainst(this, sha, shb, into, type)).ToList();
        for (int i = 0; i < Surfaces.Count; i++)
        {
            ssn[i].Bsp = null;
            ssn[i].Edges = new SEdgeList();
            Surfaces[i].NewH = into.Surfaces.AddAndAssignId(ssn[i]);
        }
    }

    private void MakeIntersectionCurvesAgainst(SShell agnst, SShell into)
    {
        foreach (ShellSurface sa in Surfaces)
        {
            foreach (ShellSurface sb in agnst.Surfaces)
            {
                // Each pair adds zero or more curves to into.
                sa.IntersectAgainst(sb, this, agnst, into);
            }
        }
    }

    private void CleanupAfterBoolean()
    {
        foreach (ShellSurface ss in Surfaces) ss.Edges = new SEdgeList();
    }

    /// <summary>After a Boolean or assembly, rewrite the curves' surface handles to the
    /// surfaces' new handles.</summary>
    private void RewriteSurfaceHandlesForCurves(SShell a, SShell b)
    {
        foreach (SCurve sc in Curves)
        {
            uint ha = sc.GetSurfaceA(a, b).NewH, hb = sc.GetSurfaceB(a, b).NewH;
            sc.SurfA = ha;
            sc.SurfB = hb;
        }
    }

    /// <summary>Build every surface's classifying BSP and xyz edges.</summary>
    /// <param name="useCurvesFrom">A shell holding split copies of the curves, or <see langword="null"/>.</param>
    public void MakeClassifyingBsps(SShell? useCurvesFrom)
    {
        foreach (ShellSurface s in Surfaces) s.MakeClassifyingBsp(this, useCurvesFrom);
    }

    /// <summary>All points where the line through a and b meets the shell's surfaces.</summary>
    /// <param name="a">The first point of the line.</param>
    /// <param name="b">The second point of the line.</param>
    /// <param name="il">The list to add the intersections to.</param>
    /// <param name="asSegment">Whether to intersect only the open segment from a to b.</param>
    /// <param name="trimmed">Whether to drop points outside the trims.</param>
    /// <param name="inclTangent">Whether to report points where the line is tangent to a cylinder.</param>
    public void AllPointsIntersecting(Vector a, Vector b, List<SInter> il, bool asSegment, bool trimmed, bool inclTangent)
    {
        foreach (ShellSurface ss in Surfaces) ss.AllPointsIntersecting(a, b, il, asSegment, trimmed, inclTangent);
    }

    // ---- Classification ----------------------------------------------------------------------

    /// <summary>The class of the region along edge_n from an edge on a surface with normal
    /// inter_surf_n; the edge's own surface has normal edge_surf_n.</summary>
    /// <param name="edgeN">The direction of the region, in the edge's surface, away from the edge.</param>
    /// <param name="interSurfN">The outward normal of the shell's surface that the edge lies on.</param>
    /// <param name="edgeSurfN">The normal of the edge's own surface.</param>
    public static ShellClass ClassifyRegion(Vector edgeN, Vector interSurfN, Vector edgeSurfN)
    {
        double dot = interSurfN.DirectionCosineWith(edgeN);
        if (Math.Abs(dot) < DotpTol)
        {
            // The edge's surface and the edge-on-face surface are coincident.
            return interSurfN.Dot(edgeSurfN) > 0 ? ShellClass.CoincidentSame : ShellClass.CoincidentOpposite;
        }
        return dot > 0 ? ShellClass.Outside : ShellClass.Inside;
    }

    // Vectors in 6 arbitrary directions covering 4 of the 8 octants, as overlapping triples.
    private static readonly double[] RandomDirs = { 1.278, 5.0103, 9.427, -2.331, 7.13, 2.954, 5.034, -4.777 };

    /// <summary>
    /// A face of our shell meets the classified surface edge-on and lies in its tangent plane
    /// at p; probe the face a little way in from the shell's edge, and report its deviation
    /// from that plane along nu. f is the direction probed, into the face.
    /// </summary>
    private static double ProbeTangentFace(SSurface srf, Vector p, Vector interEdgeN, Vector nu, out Vector f, out bool flat)
    {
        Vector c00 = srf.Ctrl[0, 0], cm0 = srf.Ctrl[srf.DegM, 0], c0n = srf.Ctrl[0, srf.DegN],
               cmn = srf.Ctrl[srf.DegM, srf.DegN];
        double size = Math.Max(Math.Max(cm0.Minus(c00).Magnitude(), c0n.Minus(c00).Magnitude()),
                               cmn.Minus(c00).Magnitude());
        // interEdgeN points out of the face, so negate it to probe into it.
        f = interEdgeN.ScaledBy(-1).WithMagnitude(Math.Max(size / 20, Eps.Length * 100));

        Point2d fuv = srf.ClosestPointTo(p.Plus(f), mustConverge: false);
        double dev = srf.PointAt(fuv).Minus(p).Dot(nu);
        flat = Math.Abs(dev) < Math.Max(Eps.Length, 1e-3 * f.Magnitude());
        return dev;
    }

    /// <summary>
    /// Our edge at p is on srf, and c is the class of the region of edgeSrf along edge_n. Near
    /// where the surfaces are tangent that may be wrong; so measure the signed distance of
    /// edgeSrf's point there from srf, and keep c only if it's below the refinement tolerance.
    /// </summary>
    private static ShellClass MeasureRegion(ShellClass c, SSurface srf, SSurface edgeSrf, Vector p, Vector edgeN)
    {
        Point2d quv = edgeSrf.ClosestPointTo(p.Plus(edgeN), mustConverge: false);
        Vector q = edgeSrf.PointAt(quv);
        Point2d suv = srf.ClosestPointTo(q, mustConverge: false);
        double d = q.Minus(srf.PointAt(suv)).Dot(srf.NormalAt(suv).WithMagnitude(1));
        if (Math.Abs(d) < Eps.Length / 100) return c;
        return d > 0 ? ShellClass.Outside : ShellClass.Inside;
    }

    private bool EdgeAlongShellEdge(SEdge se, Vector ea, Vector eb, Vector p)
    {
        // Our edge lies along an edge of the shell. Its midpoint might also lie on an edge
        // that just crosses it there, so check the directions too.
        bool along = p.OnLineSegment(se.A, se.B) &&
                     Math.Abs(eb.Minus(ea).DirectionCosineWith(se.B.Minus(se.A))) > Math.Cos(Math.PI / 4);
        return (ea.Equals(se.A) && eb.Equals(se.B)) || (eb.Equals(se.A) && ea.Equals(se.B)) || along;
    }

    /// <summary>
    /// Classify the regions on either side of the edge (ea, eb) of edgeSrf, at its point p:
    /// along edge_n_in (indir) and edge_n_out (outdir). The cases are edge-on-edge,
    /// edge-on-face, and otherwise inside or outside by ray casting.
    /// </summary>
    /// <param name="indir">Receives the class of the region on the inner side of the edge.</param>
    /// <param name="outdir">Receives the class of the region on the outer side of the edge.</param>
    /// <param name="ea">The start of the edge.</param>
    /// <param name="eb">The end of the edge.</param>
    /// <param name="p">The point on the edge where it is classified.</param>
    /// <param name="edgeNIn">The direction into the edge's own trim region, within its surface.</param>
    /// <param name="edgeNOut">The direction out of the edge's own trim region, within its surface.</param>
    /// <param name="surfN">The normal of the edge's surface at <paramref name="p"/>.</param>
    /// <param name="edgeSrf">The surface the edge belongs to.</param>
    /// <returns><see langword="true"/> once the edge is classified (in this port, always).</returns>
    public bool ClassifyEdge(ref ShellClass indir, ref ShellClass outdir, Vector ea, Vector eb, Vector p,
                             Vector edgeNIn, Vector edgeNOut, Vector surfN, SSurface edgeSrf)
    {
        // First, check for edge-on-edge
        int edgeInters = 0;
        var interSurfN = new Vector[2];
        var interEdgeN = new Vector[2];
        var interSrf = new SSurface?[2];
        foreach (ShellSurface srf in Surfaces)
        {
            if (srf.S.LineEntirelyOutsideBbox(ea, eb, asSegment: true)) continue;
            foreach (SEdge se in srf.Edges.L)
            {
                if (!EdgeAlongShellEdge(se, ea, eb, p)) continue;
                if (edgeInters < 2)
                {
                    Point2d pm = srf.S.ClosestPointTo(p, mustConverge: false);
                    // Normal to the surface, and to the intersecting edge within the surface
                    // pointing out, at the intersection point.
                    interSurfN[edgeInters] = srf.S.NormalAt(pm);
                    interEdgeN[edgeInters] = interSurfN[edgeInters].Cross(se.B.Minus(se.A));
                    interSrf[edgeInters] = srf.S;
                }
                edgeInters++;
            }
        }

        if (edgeInters == 2)
        {
            var dotp = new double[2];
            for (int i = 0; i < 2; i++) dotp[i] = edgeNOut.DirectionCosineWith(interSurfN[i]);

            if (Math.Abs(dotp[1]) < DotpTol)
            {
                (dotp[0], dotp[1]) = (dotp[1], dotp[0]);
                (interSurfN[0], interSurfN[1]) = (interSurfN[1], interSurfN[0]);
                (interEdgeN[0], interEdgeN[1]) = (interEdgeN[1], interEdgeN[0]);
                (interSrf[0], interSrf[1]) = (interSrf[1], interSrf[0]);
            }

            // The class of the side of our edge towards face 0, when face 0 lies in our
            // tangent plane at p and face 1 does not.
            ShellClass towards0 = surfN.Dot(interSurfN[0]) > 0 ? ShellClass.CoincidentSame : ShellClass.CoincidentOpposite;

            if (Math.Abs(dotp[0]) < DotpTol && Math.Abs(dotp[1]) >= DotpTol)
            {
                // Face 0 might be merely tangent to our surface at the shell's edge, curving
                // away from it; then that side is inside or outside, by which way it curves.
                double dev = ProbeTangentFace(interSrf[0]!, p, interEdgeN[0], surfN.WithMagnitude(1), out _, out bool flat);
                if (!flat)
                {
                    towards0 = dev * surfN.Dot(interSurfN[0]) > 0 ? ShellClass.Inside : ShellClass.Outside;
                }
            }

            if (Math.Abs(dotp[0]) < DotpTol && Math.Abs(dotp[1]) < DotpTol)
            {
                // Both faces meeting at the shell's edge lie in our tangent plane at p; probe
                // each face's actual geometry to tell coincident from tangent.
                var f = new Vector[2];
                var dev = new double[2];
                var flat = new bool[2];
                Vector nu = surfN.WithMagnitude(1);
                for (int i = 0; i < 2; i++) dev[i] = ProbeTangentFace(interSrf[i]!, p, interEdgeN[i], nu, out f[i], out flat[i]);

                var en = new[] { edgeNIn, edgeNOut };
                var res = new ShellClass[2];
                for (int s = 0; s < 2; s++)
                {
                    // Of the faces extending into this side of our edge, the one nearest our
                    // tangent plane.
                    int best = -1;
                    for (int i = 0; i < 2; i++)
                    {
                        if (f[i].Dot(en[s]) <= 0) continue;
                        if (best < 0 || Math.Abs(dev[i]) < Math.Abs(dev[best])) best = i;
                    }
                    if (best >= 0 && flat[best])
                    {
                        res[s] = surfN.Dot(interSurfN[best]) > 0 ? ShellClass.CoincidentSame : ShellClass.CoincidentOpposite;
                    }
                    else if (best >= 0)
                    {
                        res[s] = dev[best] * surfN.Dot(interSurfN[best]) > 0 ? ShellClass.Inside : ShellClass.Outside;
                    }
                    else
                    {
                        // Both faces fold back to the other side, enclosing a zero-angle wedge.
                        int nr = Math.Abs(dev[0]) < Math.Abs(dev[1]) ? 0 : 1;
                        bool material = (dev[1 - nr] - dev[nr]) * surfN.Dot(interSurfN[nr]) < 0;
                        res[s] = material ? ShellClass.Outside : ShellClass.Inside;
                    }
                }
                indir = res[0];
                outdir = res[1];
            }
            else if (Math.Abs(dotp[0]) < DotpTol && dotp[1] > DotpTol)
            {
                if (edgeNOut.Dot(interEdgeN[0]) > 0)
                {
                    indir = towards0;
                    outdir = ShellClass.Outside;
                }
                else
                {
                    indir = ShellClass.Inside;
                    outdir = towards0;
                }
            }
            else if (Math.Abs(dotp[0]) < DotpTol && dotp[1] < -DotpTol)
            {
                if (edgeNOut.Dot(interEdgeN[0]) > 0)
                {
                    indir = towards0;
                    outdir = ShellClass.Inside;
                }
                else
                {
                    indir = ShellClass.Outside;
                    outdir = towards0;
                }
            }
            else if (dotp[0] > DotpTol && dotp[1] > DotpTol)
            {
                indir = ShellClass.Inside;
                outdir = ShellClass.Outside;
            }
            else if (dotp[0] < -DotpTol && dotp[1] < -DotpTol)
            {
                indir = ShellClass.Outside;
                outdir = ShellClass.Inside;
            }
            else
            {
                // Our edge is tangent to the shell at the shell's edge: both sides get the
                // same class, outside if the shell's edge is convex, inside if reflex.
                ShellClass c = interEdgeN[1].Dot(interSurfN[0]) > 0 ? ShellClass.Outside : ShellClass.Inside;
                indir = c;
                outdir = c;
            }
            return true;
        }

        if (edgeInters >= 4 && edgeInters % 2 == 0)
        {
            // More than two faces meet along the edge (a knife edge). They divide the
            // directions about the edge into sectors alternately inside and outside; classify
            // each side against the face angularly closest to it.
            Vector edgeD = eb.Minus(ea).WithMagnitude(1);
            var en = new[] { edgeNIn, edgeNOut };
            var ep = new Vector[2];
            var bestdot = new[] { Eps.VeryNegative, Eps.VeryNegative };
            var bestn = new Vector[2];
            for (int i = 0; i < 2; i++) ep[i] = en[i].Minus(edgeD.ScaledBy(en[i].Dot(edgeD))).WithMagnitude(1);

            foreach (ShellSurface srf in Surfaces)
            {
                if (srf.S.LineEntirelyOutsideBbox(ea, eb, asSegment: true)) continue;
                foreach (SEdge se in srf.Edges.L)
                {
                    if (!EdgeAlongShellEdge(se, ea, eb, p)) continue;
                    Point2d pm = srf.S.ClosestPointTo(p, mustConverge: false);
                    Vector n = srf.S.NormalAt(pm);
                    // Tangent to the face at p, pointing into it, perpendicular to our edge.
                    Vector f = se.B.Minus(se.A).Cross(n);
                    f = f.Minus(edgeD.ScaledBy(f.Dot(edgeD)));
                    if (f.Magnitude() < Eps.Length) continue;
                    f = f.WithMagnitude(1);
                    for (int i = 0; i < 2; i++)
                    {
                        double dot = ep[i].Dot(f);
                        if (dot > bestdot[i])
                        {
                            bestdot[i] = dot;
                            bestn[i] = n;
                        }
                    }
                }
            }

            var res = new ShellClass[2];
            for (int i = 0; i < 2; i++)
            {
                double dotn = en[i].DirectionCosineWith(bestn[i]);
                if (bestdot[i] > 0 && Math.Abs(dotn) < DotpTol)
                {
                    res[i] = surfN.Dot(bestn[i]) > 0 ? ShellClass.CoincidentSame : ShellClass.CoincidentOpposite;
                }
                else
                {
                    res[i] = dotn > 0 ? ShellClass.Outside : ShellClass.Inside;
                }
            }
            indir = res[0];
            outdir = res[1];
            return true;
        }

        // Next, check for edge-on-surface. Ray casting would catch this too, but this is
        // faster (many edges are on surface) and more stable.
        foreach (ShellSurface srf in Surfaces)
        {
            if (srf.S.LineEntirelyOutsideBbox(ea, eb, asSegment: true)) continue;

            srf.S.ClosestPointTo(p, out double pu, out double pv, mustConverge: false);
            var puv = new Point2d(pu, pv);
            Vector pp = srf.S.PointAt(puv);
            if (pp.Minus(p).Magnitude() > Eps.Length) continue;

            BspClass c = srf.Bsp?.ClassifyPoint(puv, default, srf.S) ?? BspClass.Outside;
            if (c == BspClass.Outside) continue;

            // Edge-on-face (unless edge-on-edge above superseded)
            Point2d pin = srf.S.ClosestPointTo(p.Plus(edgeNIn), mustConverge: false),
                    pout = srf.S.ClosestPointTo(p.Plus(edgeNOut), mustConverge: false);
            Vector surfNIn = srf.S.NormalAt(pin), surfNOut = srf.S.NormalAt(pout);

            indir = MeasureRegion(ClassifyRegion(edgeNIn, surfNIn, surfN), srf.S, edgeSrf, p, edgeNIn);
            outdir = MeasureRegion(ClassifyRegion(edgeNOut, surfNOut, surfN), srf.S, edgeSrf, p, edgeNOut);
            return true;
        }

        // Edge is not on face or on edge; so it's either inside or outside the shell, which
        // we determine by ray casting.
        for (int cnt = 0; ; cnt++)
        {
            // A ray in a "random" direction; two-sided, but only one side counts.
            var ray = new Vector(RandomDirs[cnt], RandomDirs[cnt + 1], RandomDirs[cnt + 2]);
            var l = new List<SInter>();
            AllPointsIntersecting(p.Minus(ray), p.Plus(ray), l, asSegment: false, trimmed: true, inclTangent: false);

            // no intersections means it's outside
            indir = ShellClass.Outside;
            outdir = ShellClass.Outside;
            double dmin = Eps.VeryPositive;
            bool onEdge = false;

            foreach (SInter si in l)
            {
                double t = si.P.Minus(p).DivProjected(ray);
                if (t * ray.Magnitude() < -Eps.Length) continue; // wrong side, doesn't count

                double d = si.P.Minus(p).Magnitude();
                if (d < dmin)
                {
                    dmin = d;
                    // Strictly inside or strictly outside
                    ShellClass c = si.SurfNormal.Dot(ray) > 0 ? ShellClass.Inside : ShellClass.Outside;
                    indir = c;
                    outdir = c;
                    onEdge = si.OnEdge;
                }
            }

            // If the ray hit on an edge, try again in a different direction.
            if (!onEdge || cnt >= 5) break;
        }
        return true;
    }

    // ---- Coincident faces ------------------------------------------------------------------

    /// <summary>The trim edges of all our surfaces coincident with proto (with the same or the
    /// opposite normal), in proto's uv coordinates; flipped if the normal is opposite.</summary>
    /// <param name="proto">The surface to compare with.</param>
    /// <param name="sameNormal">Whether to take surfaces with the same normal (else the opposite one).</param>
    /// <param name="el">The list to append the edges to.</param>
    /// <param name="useCurvesFrom">A shell holding split copies of the curves, or <see langword="null"/>.</param>
    public void MakeCoincidentEdgesInto(ShellSurface proto, bool sameNormal, SEdgeList el, SShell? useCurvesFrom)
    {
        foreach (ShellSurface ss in Surfaces)
        {
            if (proto.CoincidentWith(ss, sameNormal)) ss.MakeEdgesInto(this, el, MakeAs.Xyz, useCurvesFrom);
        }

        foreach (SEdge se in el.L)
        {
            proto.S.ClosestPointTo(se.A, out double ua, out double va);
            proto.S.ClosestPointTo(se.B, out double ub, out double vb);
            if (sameNormal)
            {
                se.A = new Vector(ua, va, 0);
                se.B = new Vector(ub, vb, 0);
            }
            else
            {
                se.B = new Vector(ua, va, 0);
                se.A = new Vector(ub, vb, 0);
            }
        }
    }

    /// <summary>
    /// Merge coplanar faces with the same normal and color that touch along an edge into a
    /// single surface, with all of their trims; e.g. the two faces left where a box meets
    /// another flush. Only planes are handled.
    /// </summary>
    public void MergeCoincidentSurfaces()
    {
        foreach (ShellSurface s in Surfaces) s.Tag = 0;

        for (int i = 0; i < Surfaces.Count; i++)
        {
            ShellSurface si = Surfaces[i];
            if (si.Tag != 0) continue;
            // Let someone else clean up the empty surfaces.
            if (si.Trim.Count == 0) continue;
            if (!si.IsPlane) continue;

            var sel = new SEdgeList();
            si.MakeEdgesInto(this, sel, MakeAs.Xyz);

            bool mergedThisTime, merged = false;
            do
            {
                mergedThisTime = false;

                for (int j = i + 1; j < Surfaces.Count; j++)
                {
                    ShellSurface sj = Surfaces[j];
                    if (sj.Tag != 0) continue;
                    if (!sj.CoincidentWith(si, sameNormal: true)) continue;
                    if (sj.Color != si.Color) continue;

                    // Don't merge disjoint coincident contours; that just makes the bounding
                    // box tests less effective.
                    var tel = new SEdgeList();
                    sj.MakeEdgesInto(this, tel, MakeAs.Xyz);
                    if (!sel.ContainsEdgeFrom(tel)) continue;

                    sj.Tag = 1;
                    merged = true;
                    mergedThisTime = true;
                    sj.MakeEdgesInto(this, sel, MakeAs.Xyz);
                    sj.Trim.Clear();

                    // All references to that surface now go to this one.
                    foreach (SCurve sc in Curves)
                    {
                        if (sc.SurfA == sj.H) sc.SurfA = si.H;
                        if (sc.SurfB == sj.H) sc.SurfB = si.H;
                    }
                }
                // Merging may have made a new surface touch us, so go again.
            } while (mergedThisTime);

            if (!merged) continue;

            sel.CullExtraneousEdges();
            si.Trim.Clear();
            si.TrimFromEdgeList(sel, asUv: false);

            // Choose control points such that all the trims lie within u and v in [0, 1].
            si.S.TangentsAt(0.5, 0.5, out Vector u, out _);
            u = u.WithMagnitude(1);
            Vector n = si.S.NormalAt(0.5, 0.5).WithMagnitude(1);
            Vector v = n.Cross(u).WithMagnitude(1);

            double umax = Eps.VeryNegative, umin = Eps.VeryPositive, vmax = Eps.VeryNegative, vmin = Eps.VeryPositive;
            foreach (SEdge se in sel.L)
            {
                double ut = se.A.Dot(u), vt = se.A.Dot(v);
                umax = Math.Max(umax, ut);
                vmax = Math.Max(vmax, vt);
                umin = Math.Min(umin, ut);
                vmin = Math.Min(vmin, vt);
            }

            // The real curve could extend slightly beyond the pwl's bounding box; give it a
            // bit of extra room.
            double muv = Math.Max(umax - umin, vmax - vmin);
            double tol = muv / 50 + 3 * Tolerances.ChordTolMm;
            umax += tol;
            vmax += tol;
            umin -= tol;
            vmin -= tol;

            // u runs along +u and v along +v, so the normal points the same way.
            double nt = si.S.Ctrl[0, 0].Dot(n);
            si.S.Ctrl[0, 0] = new Vector(umin, vmin, nt).ScaleOutOfCsys(u, v, n);
            si.S.Ctrl[0, 1] = new Vector(umin, vmax, nt).ScaleOutOfCsys(u, v, n);
            si.S.Ctrl[1, 1] = new Vector(umax, vmax, nt).ScaleOutOfCsys(u, v, n);
            si.S.Ctrl[1, 0] = new Vector(umax, vmin, nt).ScaleOutOfCsys(u, v, n);
        }

        Surfaces.RemoveAll(s => s.Tag != 0);
    }
}
