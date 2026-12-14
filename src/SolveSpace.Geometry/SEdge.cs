namespace SolveSpace.Geometry;

/// <summary>A line segment from A to B, with auxiliary data (src/polygon.h, src/polygon.cpp).</summary>
public sealed class SEdge
{
    /// <summary>A general-purpose marker used by algorithms, e.g. to flag edges for removal.</summary>
    public int Tag;
    /// <summary>Auxiliary data carried with the edge (in SolveSpace, e.g. the style or an entity handle).</summary>
    public int AuxA, AuxB;
    /// <summary>The start and end points of the segment.</summary>
    public Vector A, B;

    /// <summary>Creates a degenerate edge at the origin.</summary>
    public SEdge() { }
    /// <summary>Creates an edge from <paramref name="a"/> to <paramref name="b"/>.</summary>
    /// <param name="a">The start point.</param>
    /// <param name="b">The end point.</param>
    /// <param name="auxA">The first auxiliary value.</param>
    /// <param name="auxB">The second auxiliary value.</param>
    /// <param name="tag">The initial tag.</param>
    public SEdge(Vector a, Vector b, int auxA = 0, int auxB = 0, int tag = 0)
    {
        A = a; B = b; AuxA = auxA; AuxB = auxB; Tag = tag;
    }

    /// <summary>Creates an edge from <paramref name="a"/> to <paramref name="b"/>.</summary>
    public static SEdge From(Vector a, Vector b) => new(a, b);

    /// <summary>A shallow copy of the edge.</summary>
    public SEdge Clone() => (SEdge)MemberwiseClone();

    /// <summary>The length of the segment.</summary>
    public double Length => B.Minus(A).Magnitude();

    /// <summary>
    /// Does the segment (ea, eb) cross this one? Two segments that share an endpoint do not
    /// cross, but two collinear segments that overlap do. Returns the crossing in
    /// <paramref name="pi"/>.
    /// </summary>
    /// <param name="ea">The start of the other segment.</param>
    /// <param name="eb">The end of the other segment.</param>
    /// <param name="pi">The crossing point; for overlapping collinear segments, <see cref="A"/>.</param>
    public bool EdgeCrosses(Vector ea, Vector eb, out Vector pi)
    {
        pi = Vector.Zero;
        Vector d = eb.Minus(ea);
        double tEps = Eps.Length / d.Magnitude();

        Vector dthis = B.Minus(A);
        double tthisEps = Eps.Length / dthis.Magnitude();

        if ((ea.Equals(A) && eb.Equals(B)) || (eb.Equals(A) && ea.Equals(B)))
        {
            pi = A;
            return true;
        }

        // Can't just test if distance between d and a equals distance between d and b;
        // they could be on opposite sides, since we don't have the sign.
        double m = Math.Sqrt(d.Magnitude() * dthis.Magnitude());
        if (Math.Sqrt(Math.Abs(d.Dot(dthis))) > m - Eps.Length)
        {
            // The edges are parallel.
            if (Math.Abs(A.DistanceToLine(ea, d)) > Eps.Length)
            {
                // and not coincident, so can't be intersecting
                return false;
            }
            // The edges are coincident. Make sure that neither endpoint lies on the other.
            bool inters = false;
            double t;
            t = A.Minus(ea).DivProjected(d);
            if (t > tEps && t < 1 - tEps) inters = true;
            t = B.Minus(ea).DivProjected(d);
            if (t > tEps && t < 1 - tEps) inters = true;
            t = ea.Minus(A).DivProjected(dthis);
            if (t > tthisEps && t < 1 - tthisEps) inters = true;
            t = eb.Minus(A).DivProjected(dthis);
            if (t > tthisEps && t < 1 - tthisEps) inters = true;

            if (inters)
            {
                pi = A;
                return true;
            }
            // So coincident but disjoint, okay.
            return false;
        }

        // Lines are not parallel, so look for an intersection.
        Vector p = Vector.AtIntersectionOfLines(ea, eb, A, B, out bool skew,
                                                out double tl, out double tthis);
        if (skew) return false;

        bool inOrEdge0 = tl > -tEps && tl < 1 + tEps;
        bool inOrEdge1 = tthis > -tthisEps && tthis < 1 + tthisEps;

        if (inOrEdge0 && inOrEdge1)
        {
            if (A.Equals(ea) || B.Equals(ea) || A.Equals(eb) || B.Equals(eb))
            {
                // Not an intersection if we share an endpoint with an edge
                return false;
            }
            // But it's an intersection if a vertex of one edge lies on the inside of the
            // other (or if they cross away from either's vertex).
            pi = p;
            return true;
        }
        return false;
    }

    /// <summary>Tests whether the segment (ea, eb) crosses this one; see <see cref="EdgeCrosses(Vector, Vector, out Vector)"/>.</summary>
    public bool EdgeCrosses(Vector ea, Vector eb) => EdgeCrosses(ea, eb, out _);

    /// <summary>Formats the edge as <c>A -> B</c>.</summary>
    public override string ToString() => $"{A} -> {B}";
}

/// <summary>Kind of a polygon vertex for ear clipping.</summary>
public enum EarType : uint
{
    /// <summary>Not classified yet.</summary>
    Unknown = 0,
    /// <summary>The vertex is not an ear: its triangle cannot be clipped.</summary>
    NotEar = 1,
    /// <summary>The vertex is an ear: its triangle can be clipped off.</summary>
    Ear = 2,
}

/// <summary>A vertex of a contour or a point list (src/polygon.h).</summary>
public sealed class SPoint
{
    /// <summary>A general-purpose marker used by algorithms.</summary>
    public int Tag;
    /// <summary>The ear classification used during triangulation.</summary>
    public EarType Ear;
    /// <summary>The position of the point.</summary>
    public Vector P;
    /// <summary>An auxiliary vector carried with the point (e.g. a normal or UV coordinates).</summary>
    public Vector AuxV;

    /// <summary>Creates a point at the origin.</summary>
    public SPoint() { }
    /// <summary>Creates a point at <paramref name="p"/>.</summary>
    public SPoint(Vector p) { P = p; }

    /// <summary>A shallow copy of the point.</summary>
    public SPoint Clone() => (SPoint)MemberwiseClone();
    /// <summary>Formats the position of the point.</summary>
    public override string ToString() => P.ToString();
}
