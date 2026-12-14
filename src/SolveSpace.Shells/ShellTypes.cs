using SolveSpace.Geometry;

namespace SolveSpace.Shells;

/// <summary>The Boolean operation that combines two shells.</summary>
public enum CombineAs : uint
{
    /// <summary>A ∪ B: the points in either shell.</summary>
    Union = 10,
    /// <summary>A − B: the points in A but not in B.</summary>
    Difference = 11,
    /// <summary>A ∩ B: the points in both shells.</summary>
    Intersection = 12,
}

/// <summary>Where a curve of a Boolean's result came from.</summary>
public enum CurveSource : uint
{
    /// <summary>Unknown or not set.</summary>
    None = 0,
    /// <summary>A trim curve of the first operand.</summary>
    A = 100,
    /// <summary>A trim curve of the second operand.</summary>
    B = 200,
    /// <summary>A new curve where a surface of one operand meets a surface of the other.</summary>
    Intersection = 300,
}

/// <summary>Where a region of a surface lies relative to a shell: inside, outside, or on it
/// (coincident, with the same or the opposite normal).</summary>
public enum ShellClass : uint
{
    /// <summary>Inside the shell.</summary>
    Inside = 100,
    /// <summary>Outside the shell.</summary>
    Outside = 200,
    /// <summary>On the boundary of the shell, where its outward normal points the same way.</summary>
    CoincidentSame = 300,
    /// <summary>On the boundary of the shell, where its outward normal points the opposite way.</summary>
    CoincidentOpposite = 400,
}

/// <summary>Coordinates for the piecewise linear trim edges of a surface.</summary>
public enum MakeAs : uint
{
    /// <summary>Points in space.</summary>
    Xyz = 0x00,
    /// <summary>Points (u, v, 0) in the surface's parameter space.</summary>
    Uv = 0x01,
}

/// <summary>A point of a piecewise linear trim curve. Vertices are where the curve's ends,
/// or splits against other surfaces, lie.</summary>
/// <param name="P">The position of the point.</param>
/// <param name="Vertex">Whether the point is a vertex, i.e. a place where the curve may begin or end a trim.</param>
/// <param name="Tag">A general-purpose marker used by algorithms.</param>
public record struct SCurvePt(Vector P, bool Vertex, int Tag = 0);

/// <summary>
/// A segment of a curve by which a surface is trimmed: the curve, by its handle, and the
/// start and finish of the segment. If it runs backwards then start and finish still are the
/// actual start and finish, but appear in reverse order in the curve. The surface lies to
/// the left of the trim, looking along it from outside the shell.
/// </summary>
public sealed class STrimBy
{
    /// <summary>The handle of the trim curve in the shell's <see cref="SShell.Curves"/>.</summary>
    public uint Curve;
    /// <summary>Whether the trim runs against the direction of the curve's points.</summary>
    public bool Backwards;
    /// <summary>The point where the trim starts, in the direction of the trim.</summary>
    public Vector Start;
    /// <summary>The point where the trim finishes, in the direction of the trim.</summary>
    public Vector Finish;

    /// <summary>A copy of the trim.</summary>
    public STrimBy Clone() => (STrimBy)MemberwiseClone();

    /// <summary>A trim along all of the curve.</summary>
    /// <param name="shell">The shell that holds the curve.</param>
    /// <param name="hsc">The handle of the curve.</param>
    /// <param name="backwards">Whether the trim runs against the curve.</param>
    public static STrimBy EntireCurve(SShell shell, uint hsc, bool backwards)
    {
        SCurve sc = shell.Curves.FindById(hsc);
        Vector first = sc.Pts[0].P, last = sc.Pts[^1].P;
        return backwards
            ? new STrimBy { Curve = hsc, Backwards = true, Start = last, Finish = first }
            : new STrimBy { Curve = hsc, Backwards = false, Start = first, Finish = last };
    }

    /// <summary>Formats the curve handle, direction and endpoints.</summary>
    public override string ToString() => $"trim curve {Curve}{(Backwards ? " backwards" : "")}: {Start} -> {Finish}";
}

/// <summary>An intersection point between a line and a surface.</summary>
public sealed class SInter
{
    /// <summary>A general-purpose marker; e.g. set to mark duplicates for removal.</summary>
    public int Tag;
    /// <summary>The intersection point in space.</summary>
    public Vector P;
    /// <summary>The surface that was hit.</summary>
    public ShellSurface? Srf;
    /// <summary>The (u, v) of the intersection on <see cref="Srf"/>.</summary>
    public Point2d PInter;
    /// <summary>Normal of the intersected surface, at <see cref="PInter"/>.</summary>
    public Vector SurfNormal;
    /// <summary>True if the point lies on the edge of the trim region.</summary>
    public bool OnEdge;
}

/// <summary>
/// A point where a march along the intersection of two surfaces may start or end. Where the
/// surfaces are tangent there is one for each direction in which a curve leaves the point.
/// </summary>
public sealed class MarchPoint
{
    /// <summary>A general-purpose marker used while marching.</summary>
    public int Tag;
    /// <summary>The point.</summary>
    public Vector P;
    /// <summary>The direction a curve leaves in, for a point of tangency; otherwise the
    /// inward normal to the trim edge on which the point was found.</summary>
    public Vector Dir;
    /// <summary>Whether the surfaces are tangent at the point.</summary>
    public bool Tangent;
}
