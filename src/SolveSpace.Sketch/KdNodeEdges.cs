using SolveSpace.Geometry;

namespace SolveSpace.Sketch;

/// <summary>
/// A kd-tree of edges, for O(log n) edge crossing tests (SKdNodeEdges, src/polygon.cpp).
/// An edge within <see cref="Eps.KdTree"/> of a split plane goes on both sides.
/// </summary>
public sealed class KdNodeEdges
{
    /// <summary>The axis of the split plane: 0 for x, 1 for y, 2 for z.</summary>
    public int Which; // whether C is x, y, or z
    /// <summary>The coordinate of the split plane along <see cref="Which"/>.</summary>
    public double C;
    /// <summary>The subtrees above and below the split plane; <see langword="null"/> in a leaf.</summary>
    public KdNodeEdges? Gt, Lt;
    /// <summary>The edges stored in a leaf; <see langword="null"/> in an inner node.</summary>
    public List<SEdge>? Edges;

    /// <summary>
    /// Builds a tree from the edges, splitting at the mean of their endpoints along the axis
    /// that divides them most evenly, until a split no longer separates them.
    /// </summary>
    /// <param name="sell">The edges; leaves keep references to these lists and edges.</param>
    public static KdNodeEdges From(List<SEdge> sell)
    {
        var n = new KdNodeEdges();

        // The mean of the endpoints (a median would be better).
        Vector ptAve = Vector.Zero;
        foreach (SEdge e in sell) ptAve = ptAve.Plus(e.A).Plus(e.B);
        int totaln = sell.Count;
        ptAve = ptAve.ScaledBy(1.0 / (2 * totaln));

        // For each component, see how it splits.
        int[] ltln = new int[3], gtln = new int[3];
        double[] badness = new double[3];
        foreach (SEdge e in sell)
        {
            for (int i = 0; i < 3; i++)
            {
                if (e.A.Element(i) < ptAve.Element(i) + Eps.KdTree ||
                    e.B.Element(i) < ptAve.Element(i) + Eps.KdTree) ltln[i]++;
                if (e.A.Element(i) > ptAve.Element(i) - Eps.KdTree ||
                    e.B.Element(i) > ptAve.Element(i) - Eps.KdTree) gtln[i]++;
            }
        }
        for (int i = 0; i < 3; i++) badness[i] = Math.Pow(ltln[i], 4) + Math.Pow(gtln[i], 4);

        // Choose the least bad coordinate to split along.
        if (badness[0] < badness[1] && badness[0] < badness[2]) n.Which = 0;
        else if (badness[1] < badness[2]) n.Which = 1;
        else n.Which = 2;
        n.C = ptAve.Element(n.Which);

        if (totaln < 3 || totaln == gtln[n.Which] || totaln == ltln[n.Which])
        {
            // and we're a leaf node
            n.Edges = sell;
            return n;
        }

        var gtl = new List<SEdge>();
        var ltl = new List<SEdge>();
        foreach (SEdge e in sell)
        {
            if (e.A.Element(n.Which) < n.C + Eps.KdTree || e.B.Element(n.Which) < n.C + Eps.KdTree)
                ltl.Add(e);
            if (e.A.Element(n.Which) > n.C - Eps.KdTree || e.B.Element(n.Which) > n.C - Eps.KdTree)
                gtl.Add(e);
        }

        n.Lt = From(ltl);
        n.Gt = From(gtl);
        return n;
    }

    /// <summary>
    /// Count the edges crossed by (a, b). An edge may be stored in several leaves, so each
    /// one is tagged with <paramref name="cnt"/> when tested; use a fresh value per query.
    /// </summary>
    /// <param name="a">The start of the query segment.</param>
    /// <param name="b">The end of the query segment.</param>
    /// <param name="cnt">A tag value not used by any previous query on these edges.</param>
    /// <param name="pi">The last crossing point found.</param>
    /// <returns>The number of edges crossed; see <see cref="SEdge.EdgeCrosses(Vector, Vector, out Vector)"/>.</returns>
    public int AnyEdgeCrossings(Vector a, Vector b, int cnt, out Vector pi)
    {
        pi = Vector.Zero;
        int inters = 0;
        if (Gt != null && Lt != null)
        {
            if (a.Element(Which) < C + Eps.KdTree || b.Element(Which) < C + Eps.KdTree)
            {
                inters += Lt.AnyEdgeCrossings(a, b, cnt, out Vector p1);
                if (inters > 0) pi = p1;
            }
            if (a.Element(Which) > C - Eps.KdTree || b.Element(Which) > C - Eps.KdTree)
            {
                int g = Gt.AnyEdgeCrossings(a, b, cnt, out Vector p2);
                if (g > 0) pi = p2;
                inters += g;
            }
        }
        else if (Edges != null)
        {
            foreach (SEdge se in Edges)
            {
                if (se.Tag == cnt) continue;
                if (se.EdgeCrosses(a, b, out Vector p))
                {
                    inters++;
                    pi = p;
                }
                se.Tag = cnt;
            }
        }
        return inters;
    }
}
