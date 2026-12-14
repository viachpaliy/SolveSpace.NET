namespace SolveSpace.Geometry;

/// <summary>Face id and color carried by every mesh triangle.</summary>
/// <param name="Face">The identifier of the face the triangle belongs to.</param>
/// <param name="Color">The color of the triangle.</param>
public record struct STriMeta(uint Face, RgbaColor Color);

/// <summary>A triangle with optional per-vertex normals (src/polygon.h, src/polygon.cpp).</summary>
public sealed class STriangle
{
    /// <summary>A general-purpose marker used by algorithms.</summary>
    public int Tag;
    /// <summary>The face id and color.</summary>
    public STriMeta Meta;
    /// <summary>The vertices, counter-clockwise when looking against the normal.</summary>
    public Vector A, B, C;
    /// <summary>The per-vertex normals; zero when not set.</summary>
    public Vector An, Bn, Cn;

    /// <summary>Creates a degenerate triangle at the origin.</summary>
    public STriangle() { }
    /// <summary>Creates a triangle from its vertices.</summary>
    /// <param name="a">The first vertex.</param>
    /// <param name="b">The second vertex.</param>
    /// <param name="c">The third vertex.</param>
    public STriangle(Vector a, Vector b, Vector c) { A = a; B = b; C = c; }

    /// <summary>Creates a triangle from its metadata and vertices.</summary>
    /// <param name="meta">The face id and color.</param>
    /// <param name="a">The first vertex.</param>
    /// <param name="b">The second vertex.</param>
    /// <param name="c">The third vertex.</param>
    public static STriangle From(STriMeta meta, Vector a, Vector b, Vector c) =>
        new(a, b, c) { Meta = meta };

    /// <summary>A shallow copy of the triangle.</summary>
    public STriangle Clone() => (STriangle)MemberwiseClone();

    /// <summary>The vertex with index <paramref name="i"/>: 0 for A, 1 for B, 2 for C.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="i"/> is not 0, 1 or 2.</exception>
    public Vector this[int i] => i switch
    {
        0 => A,
        1 => B,
        2 => C,
        _ => throw new ArgumentOutOfRangeException(nameof(i)),
    };

    /// <summary>Unnormalized normal, (B - A) x (C - B); its magnitude is twice the area.</summary>
    public Vector Normal() => B.Minus(A).Cross(C.Minus(B));

    /// <summary>Reverses the orientation by swapping A and B (and their normals).</summary>
    public void FlipNormal()
    {
        (A, B) = (B, A);
        (An, Bn) = (Bn, An);
    }

    /// <summary>The smallest of the three altitudes; near zero for a sliver triangle.</summary>
    public double MinAltitude()
    {
        double altA = A.DistanceToLine(B, C.Minus(B)),
               altB = B.DistanceToLine(C, A.Minus(C)),
               altC = C.DistanceToLine(A, B.Minus(A));
        return Math.Min(altA, Math.Min(altB, altC));
    }

    /// <summary>
    /// Point-in-triangle test, projected along the triangle's own normal; points on edges
    /// count as inside. Degenerate triangles contain no points.
    /// </summary>
    /// <param name="p">The point to test.</param>
    public bool ContainsPoint(Vector p)
    {
        Vector n = Normal();
        if (MinAltitude() < Eps.Length)
        {
            // shouldn't happen; zero-area triangle
            return false;
        }
        return ContainsPointProjd(n.WithMagnitude(1), p);
    }

    /// <summary>Point-in-triangle, projected along n; points on edges count as inside.</summary>
    /// <param name="n">The projection direction, a unit vector.</param>
    /// <param name="p">The point to test.</param>
    public bool ContainsPointProjd(Vector n, Vector p)
    {
        Vector ab = B.Minus(A), bc = C.Minus(B), ca = A.Minus(C);

        Vector noAb = n.Cross(ab);
        if (noAb.Dot(p) < noAb.Dot(A) - Eps.Length) return false;

        Vector noBc = n.Cross(bc);
        if (noBc.Dot(p) < noBc.Dot(B) - Eps.Length) return false;

        Vector noCa = n.Cross(ca);
        if (noCa.Dot(p) < noCa.Dot(C) - Eps.Length) return false;

        return true;
    }

    /// <summary>Map out of the coordinate system (u, v, n).</summary>
    /// <param name="u">The image of the x axis.</param>
    /// <param name="v">The image of the y axis.</param>
    /// <param name="n">The image of the z axis.</param>
    /// <returns>A transformed copy; vertex normals are transformed too.</returns>
    public STriangle Transform(Vector u, Vector v, Vector n)
    {
        STriangle tr = Clone();
        tr.A = tr.A.ScaleOutOfCsys(u, v, n);
        tr.An = tr.An.ScaleOutOfCsys(u, v, n);
        tr.B = tr.B.ScaleOutOfCsys(u, v, n);
        tr.Bn = tr.Bn.ScaleOutOfCsys(u, v, n);
        tr.C = tr.C.ScaleOutOfCsys(u, v, n);
        tr.Cn = tr.Cn.ScaleOutOfCsys(u, v, n);
        return tr;
    }

    /// <summary>
    /// Möller–Trumbore ray/triangle intersection. Back-facing triangles are culled, as in
    /// SolveSpace. Returns the ray parameter t and the intersection point.
    /// </summary>
    /// <param name="rayPoint">The origin of the ray.</param>
    /// <param name="rayDir">The direction of the ray.</param>
    /// <param name="t">The ray parameter of the hit, in units of <paramref name="rayDir"/>.</param>
    /// <param name="inters">The hit point.</param>
    /// <returns><see langword="true"/> if the ray hits the triangle and the triangle is not culled.</returns>
    public bool Raytrace(Vector rayPoint, Vector rayDir, out double t, out Vector inters)
    {
        t = 0;
        inters = Vector.Zero;
        Vector edge1 = B.Minus(A);
        Vector edge2 = C.Minus(A);

        Vector pvec = rayDir.Cross(edge2);
        // If determinant is near zero, ray lies in plane of triangle; also cull back faces.
        double det = edge1.Dot(pvec);
        if (-det < Eps.Length) return false;
        double invDet = 1.0 / det;

        Vector tvec = rayPoint.Minus(A);
        double u = tvec.Dot(pvec) * invDet;
        if (u < 0.0 || u > 1.0) return false;

        Vector qvec = tvec.Cross(edge1);
        double v = rayDir.Dot(qvec) * invDet;
        if (v < 0.0 || u + v > 1.0) return false;

        t = edge2.Dot(qvec) * invDet;
        inters = rayPoint.Plus(rayDir.ScaledBy(t));
        return true;
    }

    /// <summary>Signed volume of the tetrahedron (origin, A, B, C).</summary>
    public double SignedVolume() => A.Dot(B.Cross(C)) / 6.0;

    /// <summary>The area of the triangle.</summary>
    public double Area() => A.Minus(B).Cross(C.Minus(B)).Magnitude() / 2.0;

    /// <summary>Tests whether a vertex lies on the opposite edge, i.e. the triangle has (near-)zero area.</summary>
    public bool IsDegenerate() =>
        A.OnLineSegment(B, C) || B.OnLineSegment(A, C) || C.OnLineSegment(A, B);

    /// <summary>Formats the triangle as <c>[A, B, C]</c>.</summary>
    public override string ToString() => $"[{A}, {B}, {C}]";
}
