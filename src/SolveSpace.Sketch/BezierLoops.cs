using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>An unordered list of curves (src/srf/curve.cpp).</summary>
public sealed class SBezierList
{
    /// <summary>The curves.</summary>
    public List<SBezier> L = new();

    /// <summary>Creates an empty list.</summary>
    public SBezierList() { }
    /// <summary>Creates a list holding the given curves (not copies).</summary>
    /// <param name="curves">The curves to add.</param>
    public SBezierList(IEnumerable<SBezier> curves) { L.AddRange(curves); }

    /// <summary>The number of curves.</summary>
    public int Count => L.Count;
    /// <summary>Removes all curves.</summary>
    public void Clear() => L.Clear();

    /// <summary>Scales every curve about the origin in place.</summary>
    /// <param name="s">The scale factor.</param>
    public void ScaleSelfBy(double s)
    {
        foreach (SBezier sb in L) sb.ScaleSelfBy(s);
    }

    /// <summary>Remove curves that appear twice (in either direction); both copies if
    /// <paramref name="both"/>.</summary>
    /// <param name="both">If <see langword="true"/>, both copies of a duplicate are removed; otherwise one is kept.</param>
    public void CullIdenticalBeziers(bool both = true)
    {
        foreach (SBezier sb in L) sb.Tag = 0;
        for (int i = 0; i < L.Count; i++)
        {
            SBezier bi = L[i], bir = bi.Reversed();
            for (int j = i + 1; j < L.Count; j++)
            {
                SBezier bj = L[j];
                if (bj.Equals(bi) || bj.Equals(bir))
                {
                    if (both) bi.Tag = 1;
                    bj.Tag = 1;
                }
            }
        }
        L.RemoveAll(b => b.Tag != 0);
    }

    /// <summary>All distinct intersection points between a curve of this list and a curve of <paramref name="other"/>.</summary>
    /// <param name="other">The other list.</param>
    public List<Vector> AllIntersectionsWith(SBezierList other)
    {
        var spl = new List<Vector>();
        foreach (SBezier sba in L)
        {
            foreach (SBezier sbb in other.L)
            {
                foreach (Vector p in sbb.AllIntersectionsWith(sba))
                {
                    if (!spl.Any(q => q.Equals(p))) spl.Add(p);
                }
            }
        }
        return spl;
    }

    /// <summary>
    /// Find a plane (point p, orthonormal basis u, v) containing all the curves. If they are
    /// collinear or coincident, the free directions are chosen arbitrarily. Returns false,
    /// and a control point off the plane, if they are not coplanar.
    /// </summary>
    /// <param name="p">A point on the plane.</param>
    /// <param name="u">The first unit basis vector of the plane.</param>
    /// <param name="v">The second unit basis vector of the plane.</param>
    /// <param name="notCoplanarAt">A control point off the plane, if the curves are not coplanar.</param>
    /// <returns><see langword="true"/> if all control points lie in the plane.</returns>
    public bool GetPlaneContainingBeziers(out Vector p, out Vector u, out Vector v, out Vector notCoplanarAt)
    {
        notCoplanarAt = Vector.Zero;
        Vector pt = L.Count > 0 ? L[0].Start() : Vector.Zero;
        Vector ptFar = pt, ptOffLine = pt;

        // Get the point farthest from our arbitrary point.
        double farMax = Eps.VeryNegative;
        foreach (SBezier sb in L)
        {
            for (int i = 0; i <= sb.Deg; i++)
            {
                double m = pt.Minus(sb.Ctrl[i]).Magnitude();
                if (m > farMax)
                {
                    ptFar = sb.Ctrl[i];
                    farMax = m;
                }
            }
        }
        if (ptFar.Equals(pt))
        {
            // The points are all coincident. So neither basis vector matters.
            p = pt;
            u = Vector.UnitX;
            v = Vector.UnitY;
            return true;
        }

        // Get the point farthest from the line between pt and ptFar
        Vector dp = ptFar.Minus(pt);
        double offLineMax = Eps.VeryNegative;
        foreach (SBezier sb in L)
        {
            for (int i = 0; i <= sb.Deg; i++)
            {
                double m = sb.Ctrl[i].DistanceToLine(pt, dp);
                if (m > offLineMax)
                {
                    ptOffLine = sb.Ctrl[i];
                    offLineMax = m;
                }
            }
        }

        p = pt;
        if (offLineMax < Eps.Length)
        {
            // The points are all collinear; choose the second basis vector arbitrarily.
            u = ptFar.Minus(pt).WithMagnitude(1);
            v = u.Normal(0).WithMagnitude(1);
        }
        else
        {
            Vector nn = ptFar.Minus(pt).Cross(ptOffLine.Minus(pt));
            u = nn.Normal(0).WithMagnitude(1);
            v = nn.Normal(1).WithMagnitude(1);
        }

        // Check whether all of the points lie in that plane.
        Vector n = u.Cross(v).WithMagnitude(1);
        double d = p.Dot(n);
        foreach (SBezier sb in L)
        {
            for (int i = 0; i <= sb.Deg; i++)
            {
                if (Math.Abs(n.Dot(sb.Ctrl[i]) - d) > Eps.Length)
                {
                    notCoplanarAt = sb.Ctrl[i];
                    return false;
                }
            }
        }
        return true;
    }
}

/// <summary>Curves joined end to end into a (possibly) closed loop.</summary>
public sealed class SBezierLoop
{
    /// <summary>A general-purpose marker used while grouping loops.</summary>
    public int Tag;
    /// <summary>The curves, in order; each one starts where the previous one finishes.</summary>
    public List<SBezier> L = new();

    /// <summary>Removes all curves.</summary>
    public void Clear() => L.Clear();

    /// <summary>Tests whether the loop is non-empty and ends where it starts.</summary>
    public bool IsClosed() => L.Count > 0 && L[0].Start().Equals(L[^1].Finish());

    /// <summary>Reverses the direction of the loop in place: the order of the curves and each curve.</summary>
    public void Reverse()
    {
        L.Reverse();
        // If we didn't reverse each curve, then the next curve in list would share your
        // start, not your finish.
        foreach (SBezier sb in L) sb.Reverse();
    }

    /// <summary>Grows [umin, umax] to include the projections of all control points onto <paramref name="u"/>.</summary>
    /// <param name="u">The projection direction.</param>
    /// <param name="orig">The origin of the projection.</param>
    /// <param name="umin">The running minimum.</param>
    /// <param name="umax">The running maximum.</param>
    public void GetBoundingProjd(Vector u, Vector orig, ref double umin, ref double umax)
    {
        foreach (SBezier sb in L) sb.GetBoundingProjd(u, orig, ref umin, ref umax);
    }

    /// <summary>Piecewise linearize into a contour that is exactly closed.</summary>
    /// <param name="sc">The contour to append the points to.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    public void MakePwlInto(SContour sc, double chordTol = 0)
    {
        for (int k = 0; k < L.Count; k++)
        {
            foreach (Vector p in L[k].MakePwl(chordTol)) sc.AddPoint(p);
            // Avoid double points at join between Beziers; except that first and last
            // points should be identical.
            if (k != L.Count - 1) sc.L.RemoveAt(sc.L.Count - 1);
        }
        // Ensure that it's exactly closed, not just within a numerical tolerance.
        if (sc.L.Count > 0 && sc.L[^1].P.Equals(sc.L[0].P)) sc.L[^1] = sc.L[0].Clone();
    }

    /// <summary>
    /// Take curves out of <paramref name="sbl"/> and assemble them into one loop, reversing
    /// them as needed. Curves only join if their AuxA matches. The curves used are removed
    /// from the list even if the loop cannot be closed.
    /// </summary>
    /// <param name="sbl">The curves to take from; the used curves are removed.</param>
    /// <param name="allClosed">Set to <see langword="true"/> if the loop was closed.</param>
    /// <param name="errorAt">The open ends of the loop if it could not be closed.</param>
    public static SBezierLoop FromCurves(SBezierList sbl, out bool allClosed, out SEdge? errorAt)
    {
        var loop = new SBezierLoop();
        errorAt = null;

        if (sbl.L.Count < 1)
        {
            allClosed = false;
            return loop;
        }

        SBezier first = sbl.L[0];
        loop.L.Add(first);
        Vector start = first.Start(), hanging = first.Finish();
        int auxA = first.AuxA;
        sbl.L.RemoveAt(0);

        while (sbl.L.Count > 0 && !hanging.Equals(start))
        {
            bool foundNext = false;
            for (int i = 0; i < sbl.L.Count; i++)
            {
                SBezier test = sbl.L[i];
                if (test.Finish().Equals(hanging) && test.AuxA == auxA)
                {
                    test.Reverse();
                    // and let the next test catch it
                }
                if (test.Start().Equals(hanging) && test.AuxA == auxA)
                {
                    loop.L.Add(test);
                    hanging = test.Finish();
                    sbl.L.RemoveAt(i);
                    foundNext = true;
                    break;
                }
            }
            if (!foundNext)
            {
                // The loop completed without finding the hanging edge, so it's open
                errorAt = new SEdge(hanging, start);
                allClosed = false;
                return loop;
            }
        }

        if (hanging.Equals(start))
        {
            allClosed = true;
        }
        else
        {
            // We ran out of edges without forming a closed loop.
            errorAt = new SEdge(hanging, start);
            allClosed = false;
        }
        return loop;
    }
}

/// <summary>A set of closed loops forming one planar region (outer loops and holes).</summary>
public sealed class SBezierLoopSet
{
    /// <summary>The loops: outer loops and holes.</summary>
    public List<SBezierLoop> L = new();
    /// <summary>The normal of the plane of the loops.</summary>
    public Vector Normal;
    /// <summary>A point on the plane of the loops.</summary>
    public Vector Point;
    /// <summary>The cached signed area; 0 until <see cref="SignedArea"/> computes it.</summary>
    public double Area;

    /// <summary>
    /// Assemble all curves of <paramref name="sbl"/> (which is emptied) into loops, and
    /// piecewise linearize the closed ones into <paramref name="poly"/>. Loops that cannot be
    /// closed go to <paramref name="openContours"/> if given.
    /// </summary>
    /// <param name="sbl">The curves; the list is emptied.</param>
    /// <param name="poly">The polygon that receives the linearized closed loops; its normal is set.</param>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    /// <param name="allClosed">Set to <see langword="true"/> if every loop was closed.</param>
    /// <param name="errorAt">The open ends of the last loop that could not be closed.</param>
    /// <param name="openContours">An optional set that receives the open loops.</param>
    /// <returns>The closed loops, with <see cref="Normal"/> and <see cref="Point"/> set.</returns>
    public static SBezierLoopSet From(SBezierList sbl, SPolygon poly, double chordTol,
                                      out bool allClosed, out SEdge? errorAt,
                                      SBezierLoopSet? openContours = null)
    {
        var ret = new SBezierLoopSet();
        allClosed = true;
        errorAt = null;

        while (sbl.L.Count > 0)
        {
            SBezierLoop loop = SBezierLoop.FromCurves(sbl, out bool thisClosed, out SEdge? err);
            if (!thisClosed)
            {
                allClosed = false;
                errorAt = err;
                openContours?.L.Add(loop);
            }
            else
            {
                ret.L.Add(loop);
                loop.MakePwlInto(poly.AddEmptyContour(), chordTol);
            }
        }

        poly.Normal = poly.ComputeNormal();
        ret.Normal = poly.Normal;
        ret.Point = poly.L.Count > 0 ? poly.AnyPoint() : Vector.Zero;
        return ret;
    }

    /// <summary>Grows [umin, umax] to include the projections of all control points onto <paramref name="u"/>.</summary>
    /// <param name="u">The projection direction.</param>
    /// <param name="orig">The origin of the projection.</param>
    /// <param name="umin">The running minimum.</param>
    /// <param name="umax">The running maximum.</param>
    public void GetBoundingProjd(Vector u, Vector orig, ref double umin, ref double umax)
    {
        foreach (SBezierLoop sbl in L) sbl.GetBoundingProjd(u, orig, ref umin, ref umax);
    }

    /// <summary>The signed area of the linearized loops, computed once and cached in <see cref="Area"/>.</summary>
    public double SignedArea()
    {
        if (Area == 0.0)
        {
            SPolygon sp = MakePwl();
            sp.Normal = sp.ComputeNormal();
            Area = sp.SignedArea();
        }
        return Area;
    }

    /// <summary>Piecewise linearize each loop into one contour of a polygon.</summary>
    /// <param name="chordTol">The chord tolerance; 0 for the global default.</param>
    public SPolygon MakePwl(double chordTol = 0)
    {
        var sp = new SPolygon();
        foreach (SBezierLoop sbl in L) sbl.MakePwlInto(sp.AddEmptyContour(), chordTol);
        return sp;
    }

    /// <summary>Removes all loops.</summary>
    public void Clear() => L.Clear();
}

/// <summary>Several loop sets: the faces of a planar drawing.</summary>
public sealed class SBezierLoopSetSet
{
    /// <summary>The loop sets, one per face.</summary>
    public List<SBezierLoopSet> L = new();

    private const int OuterLoop = 10, InnerLoop = 20, UsedLoop = 30;

    /// <summary>
    /// Assemble the coplanar curves of <paramref name="sbl"/> into loops, then group each
    /// outer loop with the holes directly inside it, one <see cref="SBezierLoopSet"/> per
    /// face (SBezierLoopSetSet::FindOuterFacesFrom, for a planar surface). Directions are
    /// fixed as by <see cref="SPolygon.FixContourDirections"/>: in SolveSpace's naming outer
    /// loops are "not clockwise"; geometrically they run clockwise about the plane normal
    /// u × v, and holes run the other way.
    /// </summary>
    /// <param name="sbl">The curves; the list is emptied if they are coplanar.</param>
    /// <param name="chordTol">The chord tolerance used to linearize the loops; 0 for the global default.</param>
    /// <param name="allClosed">Set to <see langword="true"/> if every loop was closed.</param>
    /// <param name="notClosedAt">The open ends of a loop that could not be closed.</param>
    /// <param name="allCoplanar">Set to <see langword="true"/> if all curves lie in one plane; if not, nothing is assembled.</param>
    /// <param name="notCoplanarAt">A control point off the plane, if the curves are not coplanar.</param>
    /// <param name="openContours">An optional set that receives open loops and leftovers.</param>
    public void FindOuterFacesFrom(SBezierList sbl, double chordTol,
                                   out bool allClosed, out SEdge? notClosedAt,
                                   out bool allCoplanar, out Vector notCoplanarAt,
                                   SBezierLoopSet? openContours = null)
    {
        allClosed = false;
        notClosedAt = null;

        allCoplanar = sbl.GetPlaneContainingBeziers(out Vector p, out Vector u, out Vector v,
                                                    out notCoplanarAt);
        if (!allCoplanar)
        {
            // Don't even try to assemble them into loops if they're not all coplanar.
            if (openContours != null)
            {
                foreach (SBezier sb in sbl.L)
                {
                    var single = new SBezierLoop();
                    single.L.Add(sb);
                    openContours.L.Add(single);
                }
            }
            return;
        }
        Vector n = u.Cross(v);

        var spxyz = new SPolygon();
        SBezierLoopSet sbls = SBezierLoopSet.From(sbl, spxyz, chordTol, out allClosed,
                                                  out notClosedAt, openContours);
        if (sbls.L.Count != spxyz.L.Count) return;

        // Convert the xyz piecewise linear to uv piecewise linear.
        var spuv = new SPolygon { Normal = Vector.UnitZ };
        foreach (SContour sc in spxyz.L)
        {
            SContour c = spuv.AddEmptyContour();
            foreach (SPoint pt in sc.L)
            {
                Vector d = pt.P.Minus(p);
                c.AddPoint(new Vector(d.Dot(u), d.Dot(v), 0));
            }
        }

        // Fix the contour directions in uv space.
        spuv.FixContourDirections();
        for (int i = 0; i < spuv.L.Count; i++)
        {
            SContour contour = spuv.L[i];
            SBezierLoop bl = sbls.L[i];
            if (contour.Tag != 0)
            {
                // This contour got reversed, so the same must be done to the Bezier loop.
                bl.Reverse();
            }
            bl.Tag = contour.IsClockwiseProjdToNormal(spuv.Normal) ? InnerLoop : OuterLoop;
        }

        bool loopsRemaining = true;
        while (loopsRemaining)
        {
            loopsRemaining = false;
            for (int i = 0; i < sbls.L.Count; i++)
            {
                SBezierLoop loop = sbls.L[i];
                if (loop.Tag != OuterLoop) continue;

                // If this contour contains other outer loops, do those first; otherwise we
                // would steal their holes, since those also lie inside this contour.
                int j;
                for (j = 0; j < sbls.L.Count; j++)
                {
                    SBezierLoop outer = sbls.L[j];
                    if (i == j || outer.Tag != OuterLoop) continue;
                    Vector mp = spuv.L[j].AnyEdgeMidpoint();
                    if (spuv.L[i].ContainsPointProjdToNormal(spuv.Normal, mp)) break;
                }
                if (j < sbls.L.Count) continue;

                var outerAndInners = new SBezierLoopSet();
                loopsRemaining = true;
                loop.Tag = UsedLoop;
                outerAndInners.L.Add(loop);
                int auxA = loop.L.Count > 0 ? loop.L[0].AuxA : 0;

                for (j = 0; j < sbls.L.Count; j++)
                {
                    SBezierLoop inner = sbls.L[j];
                    if (inner.Tag != InnerLoop || inner.L.Count < 1) continue;
                    if (inner.L[0].AuxA != auxA) continue;

                    Vector mp = spuv.L[j].AnyEdgeMidpoint();
                    if (spuv.L[i].ContainsPointProjdToNormal(spuv.Normal, mp))
                    {
                        outerAndInners.L.Add(inner);
                        inner.Tag = UsedLoop;
                    }
                }

                outerAndInners.Point = p;
                outerAndInners.Normal = n;
                L.Add(outerAndInners);
            }
        }

        // If we have poorly-formed loops--for example, overlapping zero-area ones--then
        // we can end up with leftovers.
        foreach (SBezierLoop loop in sbls.L)
        {
            if (loop.Tag != UsedLoop) openContours?.L.Add(loop);
        }
    }

    /// <summary>A loose curve that could not be made part of a loop.</summary>
    /// <param name="sb">The curve, added as a loop set with a single one-curve loop.</param>
    public void AddOpenPath(SBezier sb)
    {
        var sbl = new SBezierLoop();
        sbl.L.Add(sb);
        var sbls = new SBezierLoopSet();
        sbls.L.Add(sbl);
        L.Add(sbls);
    }

    /// <summary>Removes all loop sets.</summary>
    public void Clear() => L.Clear();
}
