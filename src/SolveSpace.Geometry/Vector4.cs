namespace SolveSpace.Geometry;

/// <summary>
/// A homogeneous 4D point (w, x, y, z), used for rational Bezier control points:
/// the projective point (w*x, w*y, w*z, w) of a weighted control point.
/// </summary>
public readonly struct Vector4
{
    /// <summary>The weight and the weighted coordinates.</summary>
    public readonly double W, X, Y, Z;

    /// <summary>Creates a homogeneous point from its components.</summary>
    /// <param name="w">The weight.</param>
    /// <param name="x">The weighted x coordinate.</param>
    /// <param name="y">The weighted y coordinate.</param>
    /// <param name="z">The weighted z coordinate.</param>
    public Vector4(double w, double x, double y, double z) { W = w; X = x; Y = y; Z = z; }

    /// <summary>Creates a homogeneous point from its components.</summary>
    /// <param name="w">The weight.</param>
    /// <param name="x">The weighted x coordinate.</param>
    /// <param name="y">The weighted y coordinate.</param>
    /// <param name="z">The weighted z coordinate.</param>
    public static Vector4 From(double w, double x, double y, double z) => new(w, x, y, z);

    /// <summary>The weighted point: (w, w*v.x, w*v.y, w*v.z).</summary>
    /// <param name="w">The weight.</param>
    /// <param name="v">The 3D point.</param>
    public static Vector4 From(double w, Vector v) => new(w, w * v.X, w * v.Y, w * v.Z);

    /// <summary>Linear interpolation, a*(1 - t) + b*t.</summary>
    /// <param name="a">The value at t = 0.</param>
    /// <param name="b">The value at t = 1.</param>
    /// <param name="t">The interpolation parameter.</param>
    public static Vector4 Blend(Vector4 a, Vector4 b, double t) => a.ScaledBy(1 - t).Plus(b.ScaledBy(t));

    /// <summary>Component-wise sum.</summary>
    public Vector4 Plus(Vector4 b) => new(W + b.W, X + b.X, Y + b.Y, Z + b.Z);
    /// <summary>Component-wise difference.</summary>
    public Vector4 Minus(Vector4 b) => new(W - b.W, X - b.X, Y - b.Y, Z - b.Z);
    /// <summary>All four components multiplied by <paramref name="s"/>.</summary>
    public Vector4 ScaledBy(double s) => new(W * s, X * s, Y * s, Z * s);

    /// <summary>Back to 3D: (x/w, y/w, z/w).</summary>
    public Vector PerspectiveProject() => new(X / W, Y / W, Z / W);

    /// <summary>Formats the point as <c>[w; x, y, z]</c>.</summary>
    public override string ToString() => $"[{W:G6}; {X:G6}, {Y:G6}, {Z:G6}]";
}
