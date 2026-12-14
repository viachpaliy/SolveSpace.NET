namespace SolveSpace.Geometry;

/// <summary>
/// A 3D vector of real numbers (src/dsc.h, src/util.cpp). Immutable; the SolveSpace
/// method names (Plus, Minus, ScaledBy, ...) are kept, and operators are provided too.
/// </summary>
public readonly struct Vector : IEquatable<Vector>
{
    /// <summary>The components of the vector.</summary>
    public readonly double X, Y, Z;

    /// <summary>Creates a vector from its components.</summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public Vector(double x, double y, double z) { X = x; Y = y; Z = z; }

    /// <summary>The zero vector (0, 0, 0).</summary>
    public static readonly Vector Zero = new(0, 0, 0);
    /// <summary>The unit vector along the x axis.</summary>
    public static readonly Vector UnitX = new(1, 0, 0);
    /// <summary>The unit vector along the y axis.</summary>
    public static readonly Vector UnitY = new(0, 1, 0);
    /// <summary>The unit vector along the z axis.</summary>
    public static readonly Vector UnitZ = new(0, 0, 1);

    /// <summary>Creates a vector from its components.</summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public static Vector From(double x, double y, double z) => new(x, y, z);

    /// <summary>The component with index <paramref name="i"/>: 0 for x, 1 for y, 2 for z.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="i"/> is not 0, 1 or 2.</exception>
    public double Element(int i) => i switch
    {
        0 => X,
        1 => Y,
        2 => Z,
        _ => throw new ArgumentOutOfRangeException(nameof(i)),
    };

    /// <summary>A copy of this vector with component <paramref name="i"/> replaced by <paramref name="v"/>.</summary>
    /// <param name="i">The component index: 0 for x, 1 for y, 2 for z.</param>
    /// <param name="v">The new value of the component.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="i"/> is not 0, 1 or 2.</exception>
    public Vector WithElement(int i, double v) => i switch
    {
        0 => new(v, Y, Z),
        1 => new(X, v, Z),
        2 => new(X, Y, v),
        _ => throw new ArgumentOutOfRangeException(nameof(i)),
    };

    // ---- Basic arithmetic ------------------------------------------------------------

    /// <summary>Component-wise sum, this + b.</summary>
    public Vector Plus(Vector b) => new(X + b.X, Y + b.Y, Z + b.Z);
    /// <summary>Component-wise difference, this - b.</summary>
    public Vector Minus(Vector b) => new(X - b.X, Y - b.Y, Z - b.Z);
    /// <summary>The opposite vector, -this.</summary>
    public Vector Negated() => new(-X, -Y, -Z);
    /// <summary>This vector multiplied by the scalar <paramref name="s"/>.</summary>
    public Vector ScaledBy(double s) => new(X * s, Y * s, Z * s);
    /// <summary>Dot product with <paramref name="b"/>.</summary>
    public double Dot(Vector b) => X * b.X + Y * b.Y + Z * b.Z;

    /// <summary>Cross product, this × b.</summary>
    public Vector Cross(Vector b) =>
        new(-(Z * b.Y) + (Y * b.Z), (Z * b.X) - (X * b.Z), -(Y * b.X) + (X * b.Y));

    /// <summary>The squared length of the vector.</summary>
    public double MagSquared() => X * X + Y * Y + Z * Z;
    /// <summary>The length of the vector.</summary>
    public double Magnitude() => Math.Sqrt(X * X + Y * Y + Z * Z);

    /// <summary>Returns the vector scaled to magnitude <paramref name="v"/>; the zero vector
    /// stays zero.</summary>
    public Vector WithMagnitude(double v)
    {
        double m = Magnitude();
        return m == 0 ? Zero : ScaledBy(v / m);
    }

    /// <summary>Component-wise sum.</summary>
    public static Vector operator +(Vector a, Vector b) => a.Plus(b);
    /// <summary>Component-wise difference.</summary>
    public static Vector operator -(Vector a, Vector b) => a.Minus(b);
    /// <summary>The opposite vector.</summary>
    public static Vector operator -(Vector a) => a.Negated();
    /// <summary>Multiplies a vector by a scalar.</summary>
    public static Vector operator *(Vector a, double s) => a.ScaledBy(s);
    /// <summary>Multiplies a vector by a scalar.</summary>
    public static Vector operator *(double s, Vector a) => a.ScaledBy(s);
    /// <summary>Divides a vector by a scalar.</summary>
    public static Vector operator /(Vector a, double s) => a.ScaledBy(1.0 / s);

    // ---- Comparison ------------------------------------------------------------------

    /// <summary>Equal within a distance tolerance (default <see cref="Eps.Length"/>).</summary>
    /// <param name="v">The other vector.</param>
    /// <param name="tol">The distance tolerance.</param>
    public bool Equals(Vector v, double tol)
    {
        Vector dv = Minus(v);
        if (Math.Abs(dv.X) > tol) return false;
        if (Math.Abs(dv.Y) > tol) return false;
        if (Math.Abs(dv.Z) > tol) return false;
        return dv.MagSquared() < tol * tol;
    }

    /// <summary>Equal within <see cref="Eps.Length"/>. Note that this is a tolerance test,
    /// so it is not transitive; use <see cref="EqualsExactly"/> for bitwise equality.</summary>
    public bool Equals(Vector v) => Equals(v, Eps.Length);

    /// <summary>Exact (bitwise) equality of all three components.</summary>
    public bool EqualsExactly(Vector v) => X == v.X && Y == v.Y && Z == v.Z;

    /// <summary>Exact equality, as <see cref="EqualsExactly"/>, so that it is consistent with <see cref="GetHashCode"/>.</summary>
    public override bool Equals(object? obj) => obj is Vector v && EqualsExactly(v);
    /// <inheritdoc/>
    public override int GetHashCode() => HashCode.Combine(X, Y, Z);
    /// <summary>Formats the vector as <c>(x, y, z)</c>.</summary>
    public override string ToString() => $"({X:G6}, {Y:G6}, {Z:G6})";

    // ---- Geometry --------------------------------------------------------------------

    /// <summary>The cosine of the angle between this vector and <paramref name="b"/>.</summary>
    public double DirectionCosineWith(Vector b) => WithMagnitude(1).Dot(b.WithMagnitude(1));

    /// <summary>An arbitrary unit vector normal to this one (which = 0), or the cross
    /// product of this with that one (which = 1).</summary>
    /// <param name="which">0 for the first normal, 1 for the second one.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="which"/> is not 0 or 1.</exception>
    public Vector Normal(int which)
    {
        Vector n;
        double xa = Math.Abs(X), ya = Math.Abs(Y), za = Math.Abs(Z);
        if (Equals(UnitZ))
        {
            // Make things in the XY plane come out nicely.
            n = UnitX;
        }
        else if (xa < ya && xa < za)
        {
            n = new(0, Z, -Y);
        }
        else if (ya < za)
        {
            n = new(-Z, 0, X);
        }
        else
        {
            n = new(Y, -X, 0);
        }

        if (which == 1) n = Cross(n);
        else if (which != 0) throw new ArgumentOutOfRangeException(nameof(which));

        return n.WithMagnitude(1);
    }

    /// <summary>Rotates this point about an axis through <paramref name="orig"/>.</summary>
    /// <param name="orig">A point on the rotation axis.</param>
    /// <param name="axis">The direction of the axis.</param>
    /// <param name="theta">The rotation angle in radians, counter-clockwise when looking against <paramref name="axis"/>.</param>
    public Vector RotatedAbout(Vector orig, Vector axis, double theta) =>
        Minus(orig).RotatedAbout(axis, theta).Plus(orig);

    /// <summary>Rotate about an axis through the origin (Rodrigues' formula).</summary>
    /// <param name="axis">The direction of the axis; it need not be normalized.</param>
    /// <param name="theta">The rotation angle in radians, counter-clockwise when looking against <paramref name="axis"/>.</param>
    public Vector RotatedAbout(Vector axis, double theta)
    {
        double c = Math.Cos(theta), s = Math.Sin(theta);
        axis = axis.WithMagnitude(1);

        return new Vector(
            X * (c + (1 - c) * axis.X * axis.X) +
            Y * ((1 - c) * axis.X * axis.Y - s * axis.Z) +
            Z * ((1 - c) * axis.X * axis.Z + s * axis.Y),

            X * ((1 - c) * axis.Y * axis.X + s * axis.Z) +
            Y * (c + (1 - c) * axis.Y * axis.Y) +
            Z * ((1 - c) * axis.Y * axis.Z - s * axis.X),

            X * ((1 - c) * axis.Z * axis.X - s * axis.Y) +
            Y * ((1 - c) * axis.Z * axis.Y + s * axis.X) +
            Z * (c + (1 - c) * axis.Z * axis.Z));
    }

    /// <summary>Express this vector in the coordinate system (u, v, n).</summary>
    public Vector DotInToCsys(Vector u, Vector v, Vector n) => new(Dot(u), Dot(v), Dot(n));

    /// <summary>Inverse of <see cref="DotInToCsys"/>.</summary>
    public Vector ScaleOutOfCsys(Vector u, Vector v, Vector n) =>
        u.ScaledBy(X).Plus(v.ScaledBy(Y).Plus(n.ScaledBy(Z)));

    /// <summary>
    /// Expresses this point in the camera coordinate system (u, v, n) about
    /// <paramref name="origin"/> and applies a perspective division.
    /// </summary>
    /// <param name="u">The camera's right vector.</param>
    /// <param name="v">The camera's up vector.</param>
    /// <param name="n">The camera's out-of-screen vector.</param>
    /// <param name="origin">The center of projection in model coordinates.</param>
    /// <param name="cameraTan">Perspective factor; zero gives an orthographic projection.</param>
    public Vector InPerspective(Vector u, Vector v, Vector n, Vector origin, double cameraTan)
    {
        Vector r = Minus(origin).DotInToCsys(u, v, n);
        double w = 1 - r.Z * cameraTan;
        return r.ScaledBy(1 / w);
    }

    /// <summary>Distance to the infinite line through p0 with direction dp.</summary>
    /// <param name="p0">A point on the line.</param>
    /// <param name="dp">The direction of the line; it need not be normalized.</param>
    public double DistanceToLine(Vector p0, Vector dp) =>
        Minus(p0).Cross(dp).Magnitude() / dp.Magnitude();

    /// <summary>Signed distance to the plane through origin with the given unit normal.</summary>
    /// <param name="normal">The unit normal of the plane.</param>
    /// <param name="origin">A point on the plane.</param>
    public double DistanceToPlane(Vector normal, Vector origin) => Dot(normal) - origin.Dot(normal);

    /// <summary>Tests whether this point lies on the segment from <paramref name="a"/> to <paramref name="b"/>, endpoints included.</summary>
    /// <param name="a">The start of the segment.</param>
    /// <param name="b">The end of the segment.</param>
    /// <param name="tol">The distance tolerance.</param>
    public bool OnLineSegment(Vector a, Vector b, double tol = Eps.Length)
    {
        if (Equals(a, tol) || Equals(b, tol)) return true;

        Vector d = b.Minus(a);
        double m = d.MagSquared();
        double distsq = Minus(a).Cross(d).MagSquared() / m;
        if (distsq >= tol * tol) return false;

        double t = Minus(a).DivProjected(d);
        // On-endpoint already tested
        return t >= 0 && t <= 1;
    }

    /// <summary>The foot of the perpendicular from this point to the line p0 + t*dp.</summary>
    /// <param name="p0">A point on the line.</param>
    /// <param name="dp">The direction of the line; it need not be normalized.</param>
    public Vector ClosestPointOnLine(Vector p0, Vector dp)
    {
        dp = dp.WithMagnitude(1);
        // this, p0, and (p0+dp) define a plane; the min distance is in that plane.
        Vector pn = Minus(p0).Cross(dp);
        // The minimum distance line is in that plane, perpendicular to the line.
        Vector n = pn.Cross(dp);
        double d = dp.Cross(p0.Minus(this)).Magnitude();
        return Plus(n.WithMagnitude(d));
    }

    /// <summary>The scalar t such that t*delta is the projection of this onto delta.</summary>
    public double DivProjected(Vector delta) =>
        (X * delta.X + Y * delta.Y + Z * delta.Z) /
        (delta.X * delta.X + delta.Y * delta.Y + delta.Z * delta.Z);

    /// <summary>The coordinate axis closest in direction to this vector.</summary>
    public Vector ClosestOrtho()
    {
        double mx = Math.Abs(X), my = Math.Abs(Y), mz = Math.Abs(Z);
        if (mx > my && mx > mz) return new(X > 0 ? 1 : -1, 0, 0);
        if (my > mz) return new(0, Y > 0 ? 1 : -1, 0);
        return new(0, 0, Z > 0 ? 1 : -1);
    }

    /// <summary>Each component clamped into [<paramref name="minv"/>, <paramref name="maxv"/>].</summary>
    public Vector ClampWithin(double minv, double maxv) =>
        new(Math.Clamp(X, minv, maxv), Math.Clamp(Y, minv, maxv), Math.Clamp(Z, minv, maxv));

    /// <summary>The coordinates of this vector along <paramref name="u"/> and <paramref name="v"/>.</summary>
    public Point2d Project2d(Vector u, Vector v) => new(Dot(u), Dot(v));
    /// <summary>The x and y components, dropping z.</summary>
    public Point2d ProjectXy() => new(X, Y);
    /// <summary>This point in homogeneous coordinates, with weight 1.</summary>
    public Vector4 Project4d() => new(1, X, Y, Z);

    /// <summary>Projects this point into the plane through origin spanned by the
    /// orthonormal vectors u, v (Vector::ProjectInto with a workplane).</summary>
    public Vector ProjectIntoPlane(Vector origin, Vector u, Vector v) =>
        origin.Plus(Minus(origin).ProjectVectorIntoPlane(u, v));

    /// <summary>The component of this vector in the plane spanned by the orthonormal vectors u and v.</summary>
    public Vector ProjectVectorIntoPlane(Vector u, Vector v) =>
        u.ScaledBy(Dot(u)).Plus(v.ScaledBy(Dot(v)));

    // ---- Bounding boxes --------------------------------------------------------------

    /// <summary>Grows the bounding box (max, min) to include <paramref name="p"/>.</summary>
    /// <param name="p">The point to include.</param>
    /// <param name="max">The current maximum corner.</param>
    /// <param name="min">The current minimum corner.</param>
    /// <returns>The new maximum and minimum corners.</returns>
    public static (Vector max, Vector min) MakeMaxMin(Vector p, Vector max, Vector min) =>
        (new(Math.Max(max.X, p.X), Math.Max(max.Y, p.Y), Math.Max(max.Z, p.Z)),
         new(Math.Min(min.X, p.X), Math.Min(min.Y, p.Y), Math.Min(min.Z, p.Z)));

    /// <summary>
    /// Tests whether this point lies outside the box (maxv, minv) by more than
    /// <see cref="Eps.Length"/> along some axis.
    /// </summary>
    public bool OutsideAndNotOn(Vector maxv, Vector minv) =>
        X > maxv.X + Eps.Length || X < minv.X - Eps.Length ||
        Y > maxv.Y + Eps.Length || Y < minv.Y - Eps.Length ||
        Z > maxv.Z + Eps.Length || Z < minv.Z - Eps.Length;

    /// <summary>Tests whether two boxes are separated by more than <see cref="Eps.Length"/> along some axis.</summary>
    /// <param name="amax">The maximum corner of the first box.</param>
    /// <param name="amin">The minimum corner of the first box.</param>
    /// <param name="bmax">The maximum corner of the second box.</param>
    /// <param name="bmin">The minimum corner of the second box.</param>
    public static bool BoundingBoxesDisjoint(Vector amax, Vector amin, Vector bmax, Vector bmin)
    {
        for (int i = 0; i < 3; i++)
        {
            if (amax.Element(i) < bmin.Element(i) - Eps.Length) return true;
            if (amin.Element(i) > bmax.Element(i) + Eps.Length) return true;
        }
        return false;
    }

    /// <summary>Tests whether the line (or segment) through p0 and p1 hits a face of the box (amax, amin).</summary>
    /// <param name="amax">The maximum corner of the box.</param>
    /// <param name="amin">The minimum corner of the box.</param>
    /// <param name="p0">The first point of the line; the start of the segment.</param>
    /// <param name="p1">The second point of the line; the end of the segment.</param>
    /// <param name="asSegment">If <see langword="true"/>, only the segment from p0 to p1 is tested.</param>
    public static bool BoundingBoxIntersectsLine(Vector amax, Vector amin,
                                                 Vector p0, Vector p1, bool asSegment)
    {
        Vector dp = p1.Minus(p0);
        double lp = dp.Magnitude();
        dp = dp.ScaledBy(1.0 / lp);

        for (int i = 0; i < 3; i++)
        {
            int j = MathUtil.Wrap(i + 1, 3), k = MathUtil.Wrap(i + 2, 3);
            if (lp * Math.Abs(dp.Element(i)) < Eps.Length) continue; // parallel to plane

            for (int a = 0; a < 2; a++)
            {
                double d = (a == 0) ? amax.Element(i) : amin.Element(i);
                // n dot (p0 + t*dp) = d
                double t = (d - p0.Element(i)) / dp.Element(i);
                Vector p = p0.Plus(dp.ScaledBy(t));

                if (asSegment && (t < -Eps.Length || t > (lp + Eps.Length))) continue;

                if (p.Element(j) > amax.Element(j) + Eps.Length) continue;
                if (p.Element(k) > amax.Element(k) + Eps.Length) continue;
                if (p.Element(j) < amin.Element(j) - Eps.Length) continue;
                if (p.Element(k) < amin.Element(k) - Eps.Length) continue;

                return true;
            }
        }
        return false;
    }

    // ---- Intersections ---------------------------------------------------------------

    /// <summary>A point on the line of intersection of planes n1.p = d1 and n2.p = d2.</summary>
    /// <param name="n1">The normal of the first plane.</param>
    /// <param name="d1">The offset of the first plane.</param>
    /// <param name="n2">The normal of the second plane.</param>
    /// <param name="d2">The offset of the second plane.</param>
    public static Vector AtIntersectionOfPlanes(Vector n1, double d1, Vector n2, double d2)
    {
        double det = n1.Dot(n1) * n2.Dot(n2) - n1.Dot(n2) * n1.Dot(n2);
        double c1 = (d1 * n2.Dot(n2) - d2 * n1.Dot(n2)) / det;
        double c2 = (d2 * n1.Dot(n1) - d1 * n1.Dot(n2)) / det;
        return n1.ScaledBy(c1).Plus(n2.ScaledBy(c2));
    }

    /// <summary>Parameters ta, tb of the closest points between lines a0 + ta*da and
    /// b0 + tb*db.</summary>
    /// <param name="a0">A point on the first line.</param>
    /// <param name="da">The direction of the first line.</param>
    /// <param name="b0">A point on the second line.</param>
    /// <param name="db">The direction of the second line.</param>
    public static (double ta, double tb) ClosestPointBetweenLines(Vector a0, Vector da,
                                                                  Vector b0, Vector db)
    {
        // A semi-orthogonal coordinate system from those directions.
        Vector dn = da.Cross(db);  // normal to both
        Vector dna = dn.Cross(da); // normal to da
        Vector dnb = dn.Cross(db); // normal to db

        double tb = a0.Minus(b0).Dot(dna) / db.Dot(dna);
        double ta = -a0.Minus(b0).Dot(dnb) / da.Dot(dnb);
        return (ta, tb);
    }

    /// <summary>Intersection of the lines through (a0, a1) and (b0, b1). <paramref name="skew"/>
    /// is set if the lines do not actually meet.</summary>
    /// <param name="a0">The first point on line a.</param>
    /// <param name="a1">The second point on line a.</param>
    /// <param name="b0">The first point on line b.</param>
    /// <param name="b1">The second point on line b.</param>
    /// <param name="skew">Set to <see langword="true"/> if the lines do not meet.</param>
    /// <param name="ta">The parameter of the result on line a, where a0 is 0 and a1 is 1.</param>
    /// <param name="tb">The parameter of the closest point on line b, where b0 is 0 and b1 is 1.</param>
    /// <returns>The point on line a closest to line b.</returns>
    public static Vector AtIntersectionOfLines(Vector a0, Vector a1, Vector b0, Vector b1,
                                               out bool skew, out double ta, out double tb)
    {
        Vector da = a1.Minus(a0), db = b1.Minus(b0);
        (ta, tb) = ClosestPointBetweenLines(a0, da, b0, db);
        Vector pi = a0.Plus(da.ScaledBy(ta));
        skew = !pi.Equals(b0.Plus(db.ScaledBy(tb)));
        return pi;
    }

    /// <summary>Intersection of the lines through (a0, a1) and (b0, b1), assuming they meet.</summary>
    /// <param name="a0">The first point on line a.</param>
    /// <param name="a1">The second point on line a.</param>
    /// <param name="b0">The first point on line b.</param>
    /// <param name="b1">The second point on line b.</param>
    public static Vector AtIntersectionOfLines(Vector a0, Vector a1, Vector b0, Vector b1) =>
        AtIntersectionOfLines(a0, a1, b0, b1, out _, out _, out _);

    /// <summary>Intersection of the plane n·p = d with the line through p0 and p1.</summary>
    /// <param name="n">The normal of the plane.</param>
    /// <param name="d">The offset of the plane.</param>
    /// <param name="p0">The first point on the line.</param>
    /// <param name="p1">The second point on the line.</param>
    /// <param name="parallel">Set to <see langword="true"/> if the line is parallel to the plane.</param>
    /// <returns>The intersection point, or <see cref="Zero"/> if the line is parallel.</returns>
    public static Vector AtIntersectionOfPlaneAndLine(Vector n, double d, Vector p0, Vector p1,
                                                      out bool parallel)
    {
        Vector dp = p1.Minus(p0);
        if (Math.Abs(n.Dot(dp)) < Eps.Length)
        {
            parallel = true;
            return Zero;
        }
        parallel = false;
        double t = (d - n.Dot(p0)) / n.Dot(dp);
        return p0.Plus(dp.ScaledBy(t));
    }

    private static double Det2(double a1, double b1, double a2, double b2) => a1 * b2 - b1 * a2;

    private static double Det3(double a1, double b1, double c1,
                               double a2, double b2, double c2,
                               double a3, double b3, double c3) =>
        a1 * Det2(b2, c2, b3, c3) - b1 * Det2(a2, c2, a3, c3) + c1 * Det2(a2, b2, a3, b3);

    /// <summary>The point common to three planes, by Cramer's rule.</summary>
    /// <param name="na">The normal of the first plane, na·p = da.</param>
    /// <param name="da">The offset of the first plane.</param>
    /// <param name="nb">The normal of the second plane, nb·p = db.</param>
    /// <param name="db">The offset of the second plane.</param>
    /// <param name="nc">The normal of the third plane, nc·p = dc.</param>
    /// <param name="dc">The offset of the third plane.</param>
    /// <param name="parallel">Set to <see langword="true"/> if the planes have no single common point.</param>
    /// <returns>The common point, or <see cref="Zero"/> if the planes are degenerate.</returns>
    public static Vector AtIntersectionOfPlanes(Vector na, double da, Vector nb, double db,
                                                Vector nc, double dc, out bool parallel)
    {
        double det = Det3(na.X, na.Y, na.Z, nb.X, nb.Y, nb.Z, nc.X, nc.Y, nc.Z);
        if (Math.Abs(det) < 1e-10)
        {
            parallel = true;
            return Zero;
        }
        parallel = false;

        double detx = Det3(da, na.Y, na.Z, db, nb.Y, nb.Z, dc, nc.Y, nc.Z);
        double dety = Det3(na.X, da, na.Z, nb.X, db, nb.Z, nc.X, dc, nc.Z);
        double detz = Det3(na.X, na.Y, da, nb.X, nb.Y, db, nc.X, nc.Y, dc);
        return new(detx / det, dety / det, detz / det);
    }
}

/// <summary>
/// Equality comparer that treats points within <see cref="Eps.Length"/> as equal, with a
/// grid hash so that a <see cref="Dictionary{TKey, TValue}"/> can be used (VectorHash /
/// VectorPred in SolveSpace). Points very close to a grid boundary may hash differently;
/// as in SolveSpace, callers should snap coincident points first.
/// </summary>
public sealed class VectorTolerantComparer : IEqualityComparer<Vector>
{
    /// <summary>The shared instance.</summary>
    public static readonly VectorTolerantComparer Instance = new();

    /// <summary>Tests whether two points are within <see cref="Eps.Length"/> of each other.</summary>
    public bool Equals(Vector a, Vector b) => a.Equals(b, Eps.Length);

    /// <summary>A hash of the grid cell, of size 4·<see cref="Eps.Length"/>, that contains the point.</summary>
    public int GetHashCode(Vector v)
    {
        const double eps = 4.0 * Eps.Length;
        long xs = (long)Math.Floor(v.X / eps), ys = (long)Math.Floor(v.Y / eps),
             zs = (long)Math.Floor(v.Z / eps);
        return HashCode.Combine(xs, ys, zs);
    }
}
