using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>
/// A planar polygon of one or more contours; holes run opposite to outer contours
/// (src/polygon.cpp).
/// </summary>
public sealed class SPolygon
{
    /// <summary>The contours.</summary>
    public List<SContour> L = new();
    /// <summary>The normal of the plane of the polygon, which defines the direction of its contours.</summary>
    public Vector Normal;

    /// <summary>Removes all contours.</summary>
    public void Clear() => L.Clear();

    /// <summary>Appends a new, empty contour and returns it.</summary>
    public SContour AddEmptyContour()
    {
        var c = new SContour();
        L.Add(c);
        return c;
    }

    /// <summary>Sets the tag of every contour to 0.</summary>
    public void ClearTags()
    {
        foreach (SContour c in L) c.Tag = 0;
    }

    /// <summary>A deep copy of the polygon.</summary>
    public SPolygon Clone() =>
        new() { L = L.Select(c => c.Clone()).ToList(), Normal = Normal };

    /// <summary>Appends the edges of every contour to <paramref name="el"/>.</summary>
    public void MakeEdgesInto(SEdgeList el)
    {
        foreach (SContour c in L) c.MakeEdgesInto(el);
    }

    /// <summary>The unit normal of the first contour, or zero for an empty polygon.</summary>
    public Vector ComputeNormal() => L.Count == 0 ? Vector.Zero : L[0].ComputeNormal();

    /// <summary>True area only if the contours are oriented correctly, holes backwards from
    /// the outer contours (see <see cref="FixContourDirections"/>).</summary>
    public double SignedArea() => L.Sum(sc => sc.SignedAreaProjdToNormal(Normal));

    /// <summary>Tests whether <paramref name="p"/> is inside the polygon by the even-odd rule, projected along <see cref="Normal"/>.</summary>
    public bool ContainsPoint(Vector p) => WindingNumberForPoint(p) % 2 == 1;

    /// <summary>How many contours enclose p, projected along <see cref="Normal"/>.</summary>
    public int WindingNumberForPoint(Vector p) =>
        L.Count(sc => sc.ContainsPointProjdToNormal(Normal, p));

    /// <summary>
    /// Orient outer contours and holes in opposite directions, by counting how many other
    /// contours enclose each one. On return a contour's tag is 1 if it was reversed, and
    /// <see cref="SContour.TimesEnclosed"/> holds its nesting depth.
    /// </summary>
    /// <remarks>
    /// Outer contours get a non-negative <see cref="SContour.SignedAreaProjdToNormal"/>
    /// (SolveSpace calls them "not clockwise", see
    /// <see cref="SContour.IsClockwiseProjdToNormal"/>). Geometrically, in the right-handed
    /// basis (u, v, <see cref="Normal"/>), outer contours run clockwise and holes
    /// counter-clockwise.
    /// </remarks>
    public void FixContourDirections()
    {
        ClearTags();
        for (int i = 0; i < L.Count; i++)
        {
            SContour sc = L[i];
            if (sc.L.Count < 2) continue;
            // The contours may not intersect, but they may share vertices; so testing a
            // vertex for point-in-polygon may fail, but the midpoint of an edge is okay.
            Vector pt = sc.L[0].P.Plus(sc.L[1].P).ScaledBy(0.5);

            sc.TimesEnclosed = 0;
            bool outer = true;
            for (int j = 0; j < L.Count; j++)
            {
                if (i == j) continue;
                if (L[j].ContainsPointProjdToNormal(Normal, pt))
                {
                    outer = !outer;
                    sc.TimesEnclosed++;
                }
            }

            bool clockwise = sc.IsClockwiseProjdToNormal(Normal);
            if ((clockwise && outer) || (!clockwise && !outer))
            {
                sc.Reverse();
                sc.Tag = 1;
            }
        }
    }

    /// <summary>Tests whether the polygon has no contours or its first contour has no points.</summary>
    public bool IsEmpty() => L.Count == 0 || L[0].L.Count == 0;

    /// <summary>The first point of the first contour.</summary>
    /// <exception cref="InvalidOperationException">The polygon is empty.</exception>
    public Vector AnyPoint()
    {
        if (IsEmpty()) throw new InvalidOperationException("Need at least one point");
        return L[0].L[0].P;
    }

    /// <summary>Does any edge cross another (using a kd-tree of the edges)? Returns where
    /// in <paramref name="intersectsAt"/>.</summary>
    /// <param name="intersectsAt">A crossing point, if any.</param>
    public bool SelfIntersecting(out Vector intersectsAt)
    {
        intersectsAt = Vector.Zero;
        var el = new SEdgeList();
        MakeEdgesInto(el);
        if (el.Count == 0) return false;
        KdNodeEdges kdtree = KdNodeEdges.From(el.L);

        int cnt = 1;
        el.ClearTags();
        foreach (SEdge se in el.L)
        {
            // Every edge crosses itself (identical edges count), so exactly one is fine.
            int inters = kdtree.AnyEdgeCrossings(se.A, se.B, cnt, out Vector at);
            if (inters != 1)
            {
                intersectsAt = at;
                return true;
            }
            cnt++;
        }
        return false;
    }

    /// <summary>Tests whether any edge of the polygon crosses another.</summary>
    public bool SelfIntersecting() => SelfIntersecting(out _);

    /// <summary>Express every point in the coordinate system (u, v, n).</summary>
    /// <param name="u">The x axis of the target coordinate system.</param>
    /// <param name="v">The y axis of the target coordinate system.</param>
    /// <param name="n">The z axis of the target coordinate system.</param>
    /// <returns>A new polygon; its <see cref="Normal"/> is not set.</returns>
    public SPolygon InverseTransform(Vector u, Vector v, Vector n)
    {
        var sp = new SPolygon();
        foreach (SContour sc in L)
        {
            var tsc = new SContour { TimesEnclosed = sc.TimesEnclosed };
            foreach (SPoint p in sc.L) tsc.AddPoint(p.P.DotInToCsys(u, v, n));
            sp.L.Add(tsc);
        }
        return sp;
    }

    /// <summary>Cutter radius compensation of every contour; the polygon must be in the xy
    /// plane with contours directed for normal (0, 0, -1).</summary>
    /// <param name="r">The offset distance; the sign selects the side.</param>
    /// <returns>A new polygon with one offset contour per contour.</returns>
    public SPolygon Offset(double r)
    {
        var dest = new SPolygon { Normal = Normal };
        foreach (SContour sc in L) sc.OffsetInto(dest.AddEmptyContour(), r);
        return dest;
    }
}
