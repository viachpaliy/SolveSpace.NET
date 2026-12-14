using SolveSpace.Geometry;
using SolveSpace.Sketch;

namespace SolveSpace.Shells;

// Trimming a surface for a Boolean (boolean.cpp).
public sealed partial class ShellSurface
{
    private static bool KeepRegion(CombineAs type, bool opA, ShellClass shell, ShellClass orig)
    {
        bool inShell = shell == ShellClass.Inside,
             outSide = shell == ShellClass.Outside,
             coincSame = shell == ShellClass.CoincidentSame,
             coincOpp = shell == ShellClass.CoincidentOpposite,
             inOrig = orig == ShellClass.Inside;

        if (!inOrig) return false;

        return type switch
        {
            CombineAs.Union => opA ? outSide : outSide || coincSame,
            CombineAs.Difference => opA ? outSide || coincOpp : inShell,
            CombineAs.Intersection => opA ? inShell : inShell || coincSame,
            _ => throw new ArgumentOutOfRangeException(nameof(type)),
        };
    }

    /// <summary>Keep an edge if the region on its inner side is kept and the one on its
    /// outer side isn't.</summary>
    private static bool KeepEdge(CombineAs type, bool opA, ShellClass indirShell, ShellClass outdirShell,
                                 ShellClass indirOrig, ShellClass outdirOrig) =>
        KeepRegion(type, opA, indirShell, indirOrig) && !KeepRegion(type, opA, outdirShell, outdirOrig);

    private static void TagByClassifiedEdge(BspClass bspclass, out ShellClass indir, out ShellClass outdir)
    {
        switch (bspclass)
        {
            case BspClass.Inside:
                indir = ShellClass.Inside;
                outdir = ShellClass.Inside;
                break;
            case BspClass.Outside:
                indir = ShellClass.Outside;
                outdir = ShellClass.Outside;
                break;
            case BspClass.EdgeParallel:
                indir = ShellClass.Inside;
                outdir = ShellClass.Outside;
                break;
            case BspClass.EdgeAntiparallel:
                indir = ShellClass.Outside;
                outdir = ShellClass.Inside;
                break;
            default:
                indir = ShellClass.Outside;
                outdir = ShellClass.Outside;
                break;
        }
    }

    /// <summary>
    /// Move from src to dest a chain of edges that share endpoints, such that no point of the
    /// avoid list occurs in the middle of the chain. src must not be empty.
    /// </summary>
    internal static void FindChainAvoiding(SEdgeList src, SEdgeList dest, SPointList avoid)
    {
        // Start with an arbitrary edge.
        dest.L.Add(src.L[0]);
        src.ClearTags();
        src.L[0].Tag = 1;

        bool added;
        do
        {
            added = false;
            // The start and finish of the current edge chain
            Vector s = dest.L[0].A, f = dest.L[^1].B;

            // We can attach a new edge at the start or finish, as long as that point isn't in
            // the list of points to avoid.
            bool startOkay = !avoid.ContainsPoint(s), finishOkay = !avoid.ContainsPoint(f);

            foreach (SEdge se in src.L)
            {
                if (se.Tag != 0) continue;
                if (startOkay && s.Equals(se.B))
                {
                    dest.L.Insert(0, se);
                    s = se.A;
                    se.Tag = 1;
                    startOkay = !avoid.ContainsPoint(s);
                }
                else if (finishOkay && f.Equals(se.A))
                {
                    dest.L.Add(se);
                    f = se.B;
                    se.Tag = 1;
                    finishOkay = !avoid.ContainsPoint(f);
                }
                else
                {
                    continue;
                }
                added = true;
            }
        } while (added);

        src.L.RemoveAll(e => e.Tag != 0);
    }

    /// <summary>
    /// For the edge (auv, buv) of the trim polygon, from the curve auxA of shell: its midpoint
    /// pt (refined onto the curve), the surface normal there, and the vectors from pt a little
    /// way into and out of the trim region, within the surface.
    /// </summary>
    private void EdgeNormalsWithinSurface(Point2d auv, Point2d buv, out Vector pt, out Vector enin,
                                          out Vector enout, out Vector surfn, uint auxA,
                                          SShell shell, SShell sha, SShell shb)
    {
        // the midpoint of the edge
        Point2d muv = auv.Plus(buv).ScaledBy(0.5);
        pt = S.PointAt(muv);

        // If this edge just approximates a curve, refine the midpoint onto the curve, so that
        // tests like point-on-face work.
        SCurve sc = shell.Curves.FindById(auxA);
        if (sc.IsExact && sc.Exact.Deg != 1)
        {
            double t = sc.Exact.ClosestPointTo(pt, mustConverge: false);
            pt = sc.Exact.PointAt(t);
        }
        else if (!sc.IsExact)
        {
            ShellSurface trimmedA = sc.GetSurfaceA(sha, shb), trimmedB = sc.GetSurfaceB(sha, shb);
            pt = trimmedA.S.ClosestPointOnThisAndSurface(trimmedB.S, pt);
        }
        muv = S.ClosestPointTo(pt);

        surfn = S.NormalAt(muv.X, muv.Y);

        // The edge's inner normal in xyz. Probe at the chord tolerance, but never more than a
        // fraction of the edge's own length.
        Vector ab = S.PointAt(auv).Minus(S.PointAt(buv));
        Vector enxyz = ab.Cross(surfn).WithMagnitude(Math.Min(Tolerances.ChordTolMm, ab.Magnitude() / 10));
        // And from that the edge's inner normal in uv, perpendicular to the edge in xyz.
        S.TangentsAt(muv.X, muv.Y, out Vector tu, out Vector tv);
        Vector n = tu.Cross(tv);
        Vector ty = n.Cross(tu).ScaledBy(1.0 / tu.MagSquared());
        Vector tx = tv.Cross(n).ScaledBy(1.0 / tv.MagSquared());

        var enuv = new Point2d(enxyz.Dot(tx) / tx.MagSquared(), enxyz.Dot(ty) / ty.MagSquared());

        // The inner and outer normals in xyz; not necessarily antiparallel on a curved surface.
        Vector pin = S.PointAt(muv.Minus(enuv)), pout = S.PointAt(muv.Plus(enuv));
        enin = pin.Minus(pt);
        enout = pout.Minus(pt);
    }

    /// <summary>
    /// A copy of this surface (of <paramref name="parent"/>, which is sha or shb), trimmed
    /// against the other shell as appropriate for the operation. Its trims use the split
    /// curves, and the intersection curves, in <paramref name="into"/>.
    /// </summary>
    internal ShellSurface MakeCopyTrimAgainst(SShell parent, SShell sha, SShell shb, SShell into, CombineAs type)
    {
        bool opA = parent == sha;
        SShell agnst = opA ? shb : sha;

        // The returned surface is identical, just the trim curves change
        var ret = new ShellSurface(S.Clone()) { H = H, NewH = NewH, Tag = Tag, Bsp = Bsp, Edges = Edges };

        // First, the existing trim curves, updated to use the split curves.
        foreach (STrimBy stb in Trim)
        {
            STrimBy stn = stb.Clone();
            stn.Curve = parent.Curves.FindById(stn.Curve).NewH;
            ret.Trim.Add(stn);
        }

        // The second operand of a Boolean difference gets turned inside out
        if (type == CombineAs.Difference && !opA) ret.Reverse();

        // Build up our original trim polygon; the coordinates could have changed if we just
        // flipped the surface normal, and we use the split curves.
        var orig = new SEdgeList();
        ret.MakeEdgesInto(into, orig, MakeAs.Uv);
        ret.Trim.Clear();
        // which means that we can't necessarily use the old BSP...
        SBspUv? origBsp = SBspUv.From(orig, ret.S);

        // And now intersect the other shell against us
        var inter = new SEdgeList();
        foreach (SCurve sc in into.Curves)
        {
            if (sc.Source != CurveSource.Intersection) continue;
            ShellSurface ss;
            if (opA)
            {
                if (sc.SurfA != H) continue;
                ss = shb.Surfaces.FindById(sc.SurfB);
            }
            else
            {
                if (sc.SurfB != H) continue;
                ss = sha.Surfaces.FindById(sc.SurfA);
            }
            for (int i = 1; i < sc.Pts.Count; i++)
            {
                Vector a = sc.Pts[i - 1].P, b = sc.Pts[i].P;

                Point2d auv = ss.S.ClosestPointTo(a), buv = ss.S.ClosestPointTo(b);

                BspClass c = ss.Bsp?.ClassifyEdge(auv, buv, ss.S) ?? BspClass.Outside;
                if (c == BspClass.Outside) continue;

                Point2d ta2 = ret.S.ClosestPointTo(a), tb2 = ret.S.ClosestPointTo(b);
                Vector ta = ta2.ToVector(), tb = tb2.ToVector();

                Vector tn = ret.S.NormalAt(ta2), sn = ss.S.NormalAt(auv);

                // We are subtracting the portion of our surface that lies in the shell, so
                // the in-plane edge normal should point opposite to the surface normal.
                Vector tnxd = tn.Cross(b.Minus(a));
                double dot = tnxd.Dot(sn);
                if (Math.Abs(dot) < SShell.DotpTol * tnxd.Magnitude() * sn.Magnitude())
                {
                    // The surfaces are tangent along this curve; add the edge both ways, and
                    // let the classification keep the right one.
                    inter.AddEdge(ta, tb, (int)sc.H, 0);
                    inter.AddEdge(tb, ta, (int)sc.H, 1);
                    continue;
                }
                bool bkwds = dot >= 0;
                // Invert all newly created edges for intersection, and for the second operand
                // of a difference.
                if ((type == CombineAs.Difference && !opA) || type == CombineAs.Intersection) bkwds = !bkwds;
                if (bkwds) inter.AddEdge(tb, ta, (int)sc.H, 1);
                else inter.AddEdge(ta, tb, (int)sc.H, 0);
            }
        }

        // Record the points where more than two edges join, the choosing points. If two edges
        // join elsewhere, they must both be kept or both be discarded.
        var choosing = new SPointList();
        foreach (SEdge se in orig.L)
        {
            choosing.IncrementTagFor(se.A);
            choosing.IncrementTagFor(se.B);
        }
        foreach (SEdge se in inter.L)
        {
            choosing.IncrementTagFor(se.A);
            choosing.IncrementTagFor(se.B);
        }
        choosing.L.RemoveAll(sp => sp.Tag == 2);

        // The edges to trim our new surface: some of the original and intersecting edges.
        var final = new SEdgeList();

        while (orig.L.Count > 0)
        {
            var chain = new SEdgeList();
            FindChainAvoiding(orig, chain, choosing);

            // Classify any edge within the chain; they should all be the same.
            SEdge se = chain.L[chain.L.Count / 2];
            Point2d auv = se.A.ProjectXy(), buv = se.B.ProjectXy();

            ret.EdgeNormalsWithinSurface(auv, buv, out Vector pt, out Vector enin, out Vector enout,
                                         out Vector surfn, (uint)se.AuxA, into, sha, shb);

            ShellClass indirShell = ShellClass.Outside, outdirShell = ShellClass.Outside;
            ShellClass indirOrig = ShellClass.Inside, outdirOrig = ShellClass.Outside;

            agnst.ClassifyEdge(ref indirShell, ref outdirShell, ret.S.PointAt(auv), ret.S.PointAt(buv),
                               pt, enin, enout, surfn, ret.S);

            if (KeepEdge(type, opA, indirShell, outdirShell, indirOrig, outdirOrig))
            {
                foreach (SEdge e in chain.L) final.AddEdge(e.A, e.B, e.AuxA, e.AuxB);
            }
        }

        while (inter.L.Count > 0)
        {
            var chain = new SEdgeList();
            FindChainAvoiding(inter, chain, choosing);

            SEdge se = chain.L[chain.L.Count / 2];
            Point2d auv = se.A.ProjectXy(), buv = se.B.ProjectXy();

            ret.EdgeNormalsWithinSurface(auv, buv, out Vector pt, out Vector enin, out Vector enout,
                                         out Vector surfn, (uint)se.AuxA, into, sha, shb);

            ShellClass indirShell = ShellClass.Outside, outdirShell = ShellClass.Outside;

            BspClass cThis = origBsp?.ClassifyEdge(auv, buv, ret.S) ?? BspClass.Outside;

            // An intersection edge exactly along an original trim edge, the same way, is
            // redundant: the original edge provides whatever trim is needed there.
            if (cThis == BspClass.EdgeParallel) continue;

            TagByClassifiedEdge(cThis, out ShellClass indirOrig, out ShellClass outdirOrig);

            agnst.ClassifyEdge(ref indirShell, ref outdirShell, ret.S.PointAt(auv), ret.S.PointAt(buv),
                               pt, enin, enout, surfn, ret.S);

            if (KeepEdge(type, opA, indirShell, outdirShell, indirOrig, outdirOrig))
            {
                foreach (SEdge e in chain.L) final.AddEdge(e.A, e.B, e.AuxA, e.AuxB);
            }
        }

        // Cull duplicate or anti-parallel pairs of edges; we get duplicates if our surface
        // meets the other shell at an edge, where both surfaces generate an intersection edge.
        final.CullExtraneousEdges(both: true);

        // Use our reassembled edges to trim the new surface.
        ret.TrimFromEdgeList(final, asUv: true);

        var poly = new SPolygon();
        if (!final.AssemblePolygon(poly, keepDir: true)) into.BooleanFailed = true;

        return ret;
    }
}
