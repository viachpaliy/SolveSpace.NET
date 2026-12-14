using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>An unordered list of line segments (src/polygon.cpp).</summary>
public sealed class SEdgeList
{
    /// <summary>The edges.</summary>
    public readonly List<SEdge> L = new();

    /// <summary>The number of edges.</summary>
    public int Count => L.Count;

    /// <summary>Removes all edges.</summary>
    public void Clear() => L.Clear();

    /// <summary>Appends an edge from <paramref name="a"/> to <paramref name="b"/>.</summary>
    /// <param name="a">The start point.</param>
    /// <param name="b">The end point.</param>
    /// <param name="auxA">The first auxiliary value.</param>
    /// <param name="auxB">The second auxiliary value.</param>
    /// <param name="tag">The initial tag.</param>
    public void AddEdge(Vector a, Vector b, int auxA = 0, int auxB = 0, int tag = 0) =>
        L.Add(new SEdge(a, b, auxA, auxB, tag));

    /// <summary>Sets the tag of every edge to 0.</summary>
    public void ClearTags()
    {
        foreach (SEdge e in L) e.Tag = 0;
    }

    /// <summary>
    /// Join the edges end to end into closed contours. Edges may be used backwards unless
    /// <paramref name="keepDir"/>. Every edge is used once. Returns false if some contour
    /// could not be closed; <paramref name="errorAt"/> then holds its open ends. Note: this
    /// sets the edges' tags.
    /// </summary>
    /// <param name="dest">The polygon to fill; it is cleared first.</param>
    /// <param name="errorAt">The open ends of the last contour that could not be closed.</param>
    /// <param name="keepDir">If <see langword="true"/>, edges are only used in their own direction.</param>
    public bool AssemblePolygon(SPolygon dest, out SEdge? errorAt, bool keepDir = false)
    {
        dest.Clear();
        errorAt = null;
        ClearTags();

        bool allClosed = true;
        for (int i = 0; i < L.Count; i++)
        {
            if (L[i].Tag != 0) continue;
            Vector first = L[i].A, last = L[i].B;
            L[i].Tag = 1;
            // Create a new empty contour in our polygon, and finish assembling into that.
            SContour contour = dest.AddEmptyContour();
            if (!AssembleContour(first, last, contour, out SEdge? err, keepDir, i + 1))
            {
                allClosed = false;
                errorAt = err;
            }
            // But continue assembling, even if some of the contours are open
        }
        return allClosed;
    }

    /// <summary>Joins the edges end to end into closed contours; see <see cref="AssemblePolygon(SPolygon, out SEdge?, bool)"/>.</summary>
    /// <param name="dest">The polygon to fill; it is cleared first.</param>
    /// <param name="keepDir">If <see langword="true"/>, edges are only used in their own direction.</param>
    /// <returns><see langword="true"/> if every contour was closed.</returns>
    public bool AssemblePolygon(SPolygon dest, bool keepDir = false) =>
        AssemblePolygon(dest, out _, keepDir);

    private bool AssembleContour(Vector first, Vector last, SContour dest, out SEdge? errorAt,
                                 bool keepDir, int start)
    {
        errorAt = null;
        dest.AddPoint(first);
        dest.AddPoint(last);

        do
        {
            int i;
            for (i = start; i < L.Count; i++)
            {
                SEdge se = L[i];
                if (se.Tag != 0) continue;

                if (se.A.Equals(last))
                {
                    dest.AddPoint(se.B);
                    last = se.B;
                    se.Tag = 1;
                    break;
                }
                // Don't allow backwards edges if keepDir is true.
                if (!keepDir && se.B.Equals(last))
                {
                    dest.AddPoint(se.A);
                    last = se.A;
                    se.Tag = 1;
                    break;
                }
            }
            if (i >= L.Count)
            {
                // Couldn't assemble a closed contour; mark where.
                errorAt = new SEdge(first, last);
                return false;
            }
        } while (!last.Equals(first));

        return true;
    }

    /// <summary>
    /// How many edges does segment (a, b) cross? Sharing an endpoint is not a crossing, but
    /// overlapping collinear edges are. Crossing points are appended to
    /// <paramref name="crossings"/> if given.
    /// </summary>
    /// <param name="a">The start of the query segment.</param>
    /// <param name="b">The end of the query segment.</param>
    /// <param name="crossings">An optional list that receives the crossing points.</param>
    /// <returns>The number of edges crossed.</returns>
    public int AnyEdgeCrossings(Vector a, Vector b, List<Vector>? crossings = null)
    {
        int cnt = 0;
        foreach (SEdge se in L)
        {
            if (se.EdgeCrosses(a, b, out Vector pi))
            {
                cnt++;
                crossings?.Add(pi);
            }
        }
        return cnt;
    }

    /// <summary>Does any edge of <paramref name="sel"/> also appear (either direction) in this
    /// list?</summary>
    /// <param name="sel">The other list.</param>
    public bool ContainsEdgeFrom(SEdgeList sel) => L.Any(se => sel.ContainsEdge(se));

    /// <summary>Tests whether an edge with the same endpoints as <paramref name="set"/>, in either direction, is in the list.</summary>
    public bool ContainsEdge(SEdge set) =>
        L.Any(se => (se.A.Equals(set.A) && se.B.Equals(set.B)) ||
                    (se.B.Equals(set.A) && se.A.Equals(set.B)));

    /// <summary>
    /// Remove unnecessary edges: of two parallel duplicates keep one; of two anti-parallel
    /// duplicates keep none if <paramref name="both"/>, else one.
    /// </summary>
    /// <param name="both">If <see langword="true"/>, anti-parallel pairs cancel out completely.</param>
    public void CullExtraneousEdges(bool both = true)
    {
        ClearTags();
        for (int i = 0; i < L.Count; i++)
        {
            SEdge se = L[i];
            for (int j = i + 1; j < L.Count; j++)
            {
                SEdge set = L[j];
                if (set.A.Equals(se.A) && set.B.Equals(se.B))
                {
                    // Two parallel edges exist; so keep only the first one.
                    set.Tag = 1;
                }
                if (set.A.Equals(se.B) && set.B.Equals(se.A))
                {
                    // Two anti-parallel edges exist.
                    if (both) se.Tag = 1;
                    set.Tag = 1;
                }
            }
        }
        L.RemoveAll(e => e.Tag != 0);
    }

    /// <summary>The list contains only edges collinear with the line (a, b), maybe split more
    /// than necessary; merge any collinear segments that join.</summary>
    /// <param name="a">A point on the common line.</param>
    /// <param name="b">Another point on the common line, giving its direction.</param>
    public void MergeCollinearSegments(Vector a, Vector b)
    {
        Vector lineStart = a, lineDirection = b.Minus(a);
        L.Sort((x, y) => x.A.Minus(lineStart).DivProjected(lineDirection)
                          .CompareTo(y.A.Minus(lineStart).DivProjected(lineDirection)));

        ClearTags();
        SEdge? prev = null;
        foreach (SEdge now in L)
        {
            if (prev != null && prev.B.Equals(now.A) && prev.AuxA == now.AuxA)
            {
                // The previous segment joins up to us; so merge it into us.
                prev.Tag = 1;
                now.A = prev.A;
            }
            prev = now;
        }
        L.RemoveAll(e => e.Tag != 0);
    }
}
