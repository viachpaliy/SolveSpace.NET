namespace SolveSpace.Geometry;

/// <summary>A point or vector in a plane (src/dsc.h, src/util.cpp).</summary>
public readonly struct Point2d : IEquatable<Point2d>
{
    /// <summary>The coordinates of the point.</summary>
    public readonly double X, Y;

    /// <summary>Creates a point from its coordinates.</summary>
    /// <param name="x">The x coordinate.</param>
    /// <param name="y">The y coordinate.</param>
    public Point2d(double x, double y) { X = x; Y = y; }

    /// <summary>Creates a point from its coordinates.</summary>
    /// <param name="x">The x coordinate.</param>
    /// <param name="y">The y coordinate.</param>
    public static Point2d From(double x, double y) => new(x, y);
    /// <summary>Creates a point from polar coordinates.</summary>
    /// <param name="r">Distance from the origin.</param>
    /// <param name="a">Angle from the +x axis, in radians.</param>
    public static Point2d FromPolar(double r, double a) => new(r * Math.Cos(a), r * Math.Sin(a));

    /// <summary>Component-wise sum, this + b.</summary>
    public Point2d Plus(Point2d b) => new(X + b.X, Y + b.Y);
    /// <summary>Component-wise difference, this - b.</summary>
    public Point2d Minus(Point2d b) => new(X - b.X, Y - b.Y);
    /// <summary>This vector multiplied by the scalar <paramref name="s"/>.</summary>
    public Point2d ScaledBy(double s) => new(X * s, Y * s);
    /// <summary>Dot product with <paramref name="p"/>.</summary>
    public double Dot(Point2d p) => X * p.X + Y * p.Y;
    /// <summary>The squared length of the vector.</summary>
    public double MagSquared() => X * X + Y * Y;
    /// <summary>The length of the vector.</summary>
    public double Magnitude() => Math.Sqrt(X * X + Y * Y);

    /// <summary>Component-wise sum.</summary>
    public static Point2d operator +(Point2d a, Point2d b) => a.Plus(b);
    /// <summary>Component-wise difference.</summary>
    public static Point2d operator -(Point2d a, Point2d b) => a.Minus(b);
    /// <summary>Multiplies a vector by a scalar.</summary>
    public static Point2d operator *(Point2d a, double s) => a.ScaledBy(s);
    /// <summary>Multiplies a vector by a scalar.</summary>
    public static Point2d operator *(double s, Point2d a) => a.ScaledBy(s);

    /// <summary>
    /// The parameter t of the projection of this point onto the line through the origin
    /// with direction <paramref name="delta"/>, i.e. (this · delta) / |delta|².
    /// </summary>
    public double DivProjected(Point2d delta) =>
        (X * delta.X + Y * delta.Y) / (delta.X * delta.X + delta.Y * delta.Y);

    /// <summary>Angle from the +x axis, in [0, 2*pi).</summary>
    public double Angle()
    {
        double a = Math.Atan2(Y, X);
        return Math.PI + Math.IEEERemainder(a - Math.PI, 2 * Math.PI);
    }

    /// <summary>Angle of the vector from this point to <paramref name="p"/>, in [0, 2*pi).</summary>
    public double AngleTo(Point2d p) => p.Minus(this).Angle();

    /// <summary>
    /// This vector scaled to length <paramref name="v"/>. A (near-)zero vector becomes (v, 0).
    /// </summary>
    public Point2d WithMagnitude(double v)
    {
        double m = Magnitude();
        if (m < 1e-20) return new(v, 0);
        return new(X * v / m, Y * v / m);
    }

    /// <summary>Euclidean distance to <paramref name="p"/>.</summary>
    public double DistanceTo(Point2d p)
    {
        double dx = X - p.X, dy = Y - p.Y;
        return Math.Sqrt(dx * dx + dy * dy);
    }

    /// <summary>Distance to the line (or segment) p0 + t*dp.</summary>
    /// <param name="p0">A point on the line; the start of the segment.</param>
    /// <param name="dp">Direction of the line; the vector from the start to the end of the segment.</param>
    /// <param name="asSegment">If <see langword="true"/>, measure to the segment, else to the infinite line.</param>
    /// <returns>The distance, or <see cref="Eps.VeryPositive"/> if <paramref name="dp"/> is degenerate.</returns>
    public double DistanceToLine(Point2d p0, Point2d dp, bool asSegment)
    {
        double m = dp.X * dp.X + dp.Y * dp.Y;
        if (m < Eps.Length * Eps.Length) return Eps.VeryPositive;

        double t = (dp.X * (X - p0.X) + dp.Y * (Y - p0.Y)) / m;
        if (asSegment)
        {
            if (t < 0.0) return DistanceTo(p0);
            if (t > 1.0) return DistanceTo(p0.Plus(dp));
        }
        return DistanceTo(p0.Plus(dp.ScaledBy(t)));
    }

    /// <summary>
    /// Signed distance to the line (or segment) p0 + t*dp; positive on the side that
    /// <see cref="Normal"/> of <paramref name="dp"/> points to.
    /// </summary>
    /// <param name="p0">A point on the line; the start of the segment.</param>
    /// <param name="dp">Direction of the line; the vector from the start to the end of the segment.</param>
    /// <param name="asSegment">If <see langword="true"/>, measure to the segment, else to the infinite line.</param>
    /// <returns>The signed distance, or <see cref="Eps.VeryPositive"/> if <paramref name="dp"/> is degenerate.</returns>
    public double DistanceToLineSigned(Point2d p0, Point2d dp, bool asSegment)
    {
        double m = dp.X * dp.X + dp.Y * dp.Y;
        if (m < Eps.Length * Eps.Length) return Eps.VeryPositive;

        Point2d n = dp.Normal().WithMagnitude(1.0);
        double dist = n.Dot(this) - n.Dot(p0);
        if (asSegment)
        {
            double t = (dp.X * (X - p0.X) + dp.Y * (Y - p0.Y)) / m;
            double sign = dist > 0.0 ? 1.0 : -1.0;
            if (t < 0.0) return DistanceTo(p0) * sign;
            if (t > 1.0) return DistanceTo(p0.Plus(dp)) * sign;
        }
        return dist;
    }

    /// <summary>This vector rotated by -90 degrees.</summary>
    public Point2d Normal() => new(Y, -X);

    /// <summary>Tests whether two points are within <paramref name="tol"/> of each other.</summary>
    /// <param name="v">The other point.</param>
    /// <param name="tol">The distance tolerance.</param>
    public bool Equals(Point2d v, double tol)
    {
        double dx = v.X - X; if (dx < -tol || dx > tol) return false;
        double dy = v.Y - Y; if (dy < -tol || dy > tol) return false;
        return Minus(v).MagSquared() < tol * tol;
    }

    /// <summary>Tests whether two points are within <see cref="Eps.Length"/> of each other.</summary>
    public bool Equals(Point2d v) => Equals(v, Eps.Length);
    /// <summary>Exact (bitwise) equality of coordinates.</summary>
    public override bool Equals(object? obj) => obj is Point2d p && p.X == X && p.Y == Y;
    /// <inheritdoc/>
    public override int GetHashCode() => HashCode.Combine(X, Y);
    /// <summary>Formats the point as <c>(x, y)</c>.</summary>
    public override string ToString() => $"({X:G6}, {Y:G6})";

    /// <summary>Lift into 3D, in the XY plane.</summary>
    /// <param name="z">The z coordinate of the result.</param>
    public Vector ToVector(double z = 0) => new(X, Y, z);
}
