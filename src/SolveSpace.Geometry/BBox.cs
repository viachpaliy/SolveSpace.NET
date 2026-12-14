namespace SolveSpace.Geometry;

/// <summary>Axis-aligned bounding box (src/dsc.h).</summary>
public struct BBox
{
    /// <summary>The corner with the smallest x, y and z coordinates.</summary>
    public Vector MinP;
    /// <summary>The corner with the largest x, y and z coordinates.</summary>
    public Vector MaxP;

    /// <summary>An empty box, which any <see cref="Include"/> will replace.</summary>
    public static BBox Empty => new()
    {
        MinP = new(Eps.VeryPositive, Eps.VeryPositive, Eps.VeryPositive),
        MaxP = new(Eps.VeryNegative, Eps.VeryNegative, Eps.VeryNegative),
    };

    /// <summary>The smallest box containing the two given points.</summary>
    /// <param name="p0">One corner.</param>
    /// <param name="p1">The opposite corner.</param>
    /// <returns>A box whose corners are the component-wise minimum and maximum of the points.</returns>
    public static BBox From(Vector p0, Vector p1) => new()
    {
        MinP = new(Math.Min(p0.X, p1.X), Math.Min(p0.Y, p1.Y), Math.Min(p0.Z, p1.Z)),
        MaxP = new(Math.Max(p0.X, p1.X), Math.Max(p0.Y, p1.Y), Math.Max(p0.Z, p1.Z)),
    };

    /// <summary>The smallest box containing all the given points.</summary>
    /// <param name="points">The points to enclose.</param>
    /// <returns>The bounding box, or <see cref="Empty"/> if there are no points.</returns>
    public static BBox FromPoints(IEnumerable<Vector> points)
    {
        BBox b = Empty;
        foreach (Vector p in points) b.Include(p);
        return b;
    }

    /// <summary>The center of the box.</summary>
    public readonly Vector GetOrigin() => MinP.Plus(MaxP.Minus(MinP).ScaledBy(0.5));
    /// <summary>Half the size of the box along each axis.</summary>
    public readonly Vector GetExtents() => MaxP.Minus(MinP).ScaledBy(0.5);

    /// <summary>Grow the box to include a sphere of radius r about v.</summary>
    /// <param name="v">The center of the sphere.</param>
    /// <param name="r">The radius of the sphere; zero to include just the point.</param>
    public void Include(Vector v, double r = 0.0)
    {
        MinP = new(Math.Min(MinP.X, v.X - r), Math.Min(MinP.Y, v.Y - r), Math.Min(MinP.Z, v.Z - r));
        MaxP = new(Math.Max(MaxP.X, v.X + r), Math.Max(MaxP.Y, v.Y + r), Math.Max(MaxP.Z, v.Z + r));
    }

    /// <summary>Tests whether this box and another one overlap with non-zero volume.</summary>
    /// <param name="b1">The other box.</param>
    /// <returns><see langword="true"/> if the interiors of the boxes intersect.</returns>
    public readonly bool Overlaps(BBox b1)
    {
        Vector t = b1.GetOrigin().Minus(GetOrigin());
        Vector e = b1.GetExtents().Plus(GetExtents());
        return Math.Abs(t.X) < e.X && Math.Abs(t.Y) < e.Y && Math.Abs(t.Z) < e.Z;
    }

    /// <summary>2D containment test, ignoring z.</summary>
    /// <param name="p">The point to test.</param>
    /// <param name="r">Extra margin by which the box is grown before testing.</param>
    /// <returns><see langword="true"/> if the point lies within the box in x and y.</returns>
    public readonly bool Contains(Point2d p, double r = 0.0) =>
        p.X >= MinP.X - r && p.Y >= MinP.Y - r && p.X <= MaxP.X + r && p.Y <= MaxP.Y + r;

    /// <summary>Formats the box as <c>[min .. max]</c>.</summary>
    public override readonly string ToString() => $"[{MinP} .. {MaxP}]";
}
