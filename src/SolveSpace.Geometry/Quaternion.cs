namespace SolveSpace.Geometry;

/// <summary>
/// A quaternion w + vx*i + vy*j + vz*k, used to represent rotations (src/util.cpp).
/// The rotation matrix it generates has rows RotationU, RotationV, RotationN.
/// </summary>
public readonly struct Quaternion
{
    /// <summary>The scalar part (W) and the vector part (Vx, Vy, Vz).</summary>
    public readonly double W, Vx, Vy, Vz;

    /// <summary>Creates a quaternion from its components.</summary>
    /// <param name="w">The scalar part.</param>
    /// <param name="vx">The i component.</param>
    /// <param name="vy">The j component.</param>
    /// <param name="vz">The k component.</param>
    public Quaternion(double w, double vx, double vy, double vz) { W = w; Vx = vx; Vy = vy; Vz = vz; }

    /// <summary>The identity rotation, 1 + 0i + 0j + 0k.</summary>
    public static readonly Quaternion Identity = new(1, 0, 0, 0);

    /// <summary>Creates a quaternion from its components.</summary>
    /// <param name="w">The scalar part.</param>
    /// <param name="vx">The i component.</param>
    /// <param name="vy">The j component.</param>
    /// <param name="vz">The k component.</param>
    public static Quaternion From(double w, double vx, double vy, double vz) => new(w, vx, vy, vz);

    /// <summary>Rotation by <paramref name="dtheta"/> radians about <paramref name="axis"/>.</summary>
    /// <param name="axis">The rotation axis; it need not be normalized.</param>
    /// <param name="dtheta">The rotation angle, in radians.</param>
    public static Quaternion From(Vector axis, double dtheta)
    {
        double c = Math.Cos(dtheta / 2), s = Math.Sin(dtheta / 2);
        axis = axis.WithMagnitude(s);
        return new(c, axis.X, axis.Y, axis.Z);
    }

    /// <summary>The rotation taking the x and y axes to the orthonormal vectors u and v.</summary>
    /// <param name="u">The image of the x axis; a unit vector.</param>
    /// <param name="v">The image of the y axis; a unit vector perpendicular to <paramref name="u"/>.</param>
    /// <returns>A unit quaternion.</returns>
    public static Quaternion From(Vector u, Vector v)
    {
        Vector n = u.Cross(v);
        double w, vx, vy, vz, s;
        double tr = 1 + u.X + v.Y + n.Z;
        if (tr > 1e-4)
        {
            s = 2 * Math.Sqrt(tr);
            w = s / 4;
            vx = (v.Z - n.Y) / s;
            vy = (n.X - u.Z) / s;
            vz = (u.Y - v.X) / s;
        }
        else if (u.X > v.Y && u.X > n.Z)
        {
            s = 2 * Math.Sqrt(1 + u.X - v.Y - n.Z);
            w = (v.Z - n.Y) / s;
            vx = s / 4;
            vy = (u.Y + v.X) / s;
            vz = (n.X + u.Z) / s;
        }
        else if (v.Y > n.Z)
        {
            s = 2 * Math.Sqrt(1 - u.X + v.Y - n.Z);
            w = (n.X - u.Z) / s;
            vx = (u.Y + v.X) / s;
            vy = s / 4;
            vz = (v.Z + n.Y) / s;
        }
        else
        {
            s = 2 * Math.Sqrt(1 - u.X - v.Y + n.Z);
            w = (u.Y - v.X) / s;
            vx = (n.X + u.Z) / s;
            vy = (v.Z + n.Y) / s;
            vz = s / 4;
        }
        return new Quaternion(w, vx, vy, vz).WithMagnitude(1);
    }

    /// <summary>Component-wise sum.</summary>
    public Quaternion Plus(Quaternion b) => new(W + b.W, Vx + b.Vx, Vy + b.Vy, Vz + b.Vz);
    /// <summary>Component-wise difference.</summary>
    public Quaternion Minus(Quaternion b) => new(W - b.W, Vx - b.Vx, Vy - b.Vy, Vz - b.Vz);
    /// <summary>All four components multiplied by <paramref name="s"/>.</summary>
    public Quaternion ScaledBy(double s) => new(W * s, Vx * s, Vy * s, Vz * s);
    /// <summary>The norm of the quaternion.</summary>
    public double Magnitude() => Math.Sqrt(W * W + Vx * Vx + Vy * Vy + Vz * Vz);
    /// <summary>This quaternion scaled to norm <paramref name="s"/>.</summary>
    public Quaternion WithMagnitude(double s) => ScaledBy(s / Magnitude());

    /// <summary>The first row of the rotation matrix: the image of the x axis.</summary>
    public Vector RotationU() => new(
        W * W + Vx * Vx - Vy * Vy - Vz * Vz,
        2 * W * Vz + 2 * Vx * Vy,
        2 * Vx * Vz - 2 * W * Vy);

    /// <summary>The second row of the rotation matrix: the image of the y axis.</summary>
    public Vector RotationV() => new(
        2 * Vx * Vy - 2 * W * Vz,
        W * W - Vx * Vx + Vy * Vy - Vz * Vz,
        2 * W * Vx + 2 * Vy * Vz);

    /// <summary>The third row of the rotation matrix: the image of the z axis.</summary>
    public Vector RotationN() => new(
        2 * W * Vy + 2 * Vx * Vz,
        2 * Vy * Vz - 2 * W * Vx,
        W * W - Vx * Vx - Vy * Vy + Vz * Vz);

    /// <summary>Rotate a point (express it in the rotated basis).</summary>
    public Vector Rotate(Vector p) =>
        RotationU().ScaledBy(p.X).Plus(RotationV().ScaledBy(p.Y)).Plus(RotationN().ScaledBy(p.Z));

    /// <summary>The inverse rotation (the normalized conjugate).</summary>
    public Quaternion Inverse() => new Quaternion(W, -Vx, -Vy, -Vz).WithMagnitude(1);

    /// <summary>Raise a unit quaternion to a real power (fraction of the rotation).</summary>
    public Quaternion ToThe(double p)
    {
        // Avoid division by zero, or arccos of something not in its domain
        if (W >= 1 - 1e-6) return new(1, 0, 0, 0);
        if (W <= -1 + 1e-6) return new(-1, 0, 0, 0);

        Vector axis = new(Vx, Vy, Vz);
        double theta = Math.Acos(W) * p;
        axis = axis.WithMagnitude(Math.Sin(theta));
        return new(Math.Cos(theta), axis.X, axis.Y, axis.Z);
    }

    /// <summary>Hamilton product, this * b.</summary>
    public Quaternion Times(Quaternion b)
    {
        double sa = W, sb = b.W;
        Vector va = new(Vx, Vy, Vz), vb = new(b.Vx, b.Vy, b.Vz);
        Vector vr = vb.ScaledBy(sa).Plus(va.ScaledBy(sb).Plus(va.Cross(vb)));
        return new(sa * sb - va.Dot(vb), vr.X, vr.Y, vr.Z);
    }

    /// <summary>Hamilton product, a * b.</summary>
    public static Quaternion operator *(Quaternion a, Quaternion b) => a.Times(b);

    /// <summary>The rotation whose basis vectors u and v are the negated u and v of this one.</summary>
    public Quaternion Mirror() => From(RotationU().ScaledBy(-1), RotationV().ScaledBy(-1));

    /// <summary>Formats the quaternion as <c>(w; vx, vy, vz)</c>.</summary>
    public override string ToString() => $"({W:G6}; {Vx:G6}, {Vy:G6}, {Vz:G6})";
}
