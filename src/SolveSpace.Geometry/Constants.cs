namespace SolveSpace.Geometry;

/// <summary>
/// Numerical tolerances used throughout the library (src/defs.h, src/polygon.h,
/// src/srf/ratpoly.cpp).
/// </summary>
public static class Eps
{
    /// <summary>Tolerance on direction cosines.</summary>
    public const double AngleCos = 1e-6;
    /// <summary>Two points closer than this are considered coincident.</summary>
    public const double Length = 1e-6;
    /// <summary>A value larger than any coordinate in a model; used as +infinity.</summary>
    public const double VeryPositive = 1e10;
    /// <summary>A value smaller than any coordinate in a model; used as -infinity.</summary>
    public const double VeryNegative = -1e10;
    /// <summary>Convergence tolerance for Newton iterations on rational polynomials.</summary>
    public const double Ratpoly = Length / 1e2;
    /// <summary>Slop on either side of a kd-tree split plane.</summary>
    public const double KdTree = 20 * Length;
}

/// <summary>
/// Global settings that SolveSpace keeps in its application object (SS.ChordTolMm(),
/// SS.GetMaxSegments()). They control piecewise-linear approximation of curves and
/// surfaces. Every method that uses them also accepts an explicit value.
/// </summary>
public static class Tolerances
{
    /// <summary>Maximum allowed distance between a curve and its chords, in mm.</summary>
    public static double ChordTolMm { get; set; } = 0.1;

    /// <summary>
    /// A curve span shorter than 1/MaxSegments in its parameter is never split further, even
    /// if it misses the chord tolerance; this caps the number of segments per curve.
    /// SolveSpace defaults to 20 on screen and 64 for export; the default here is the export value.
    /// </summary>
    public static int MaxSegments { get; set; } = 64;
}

/// <summary>Small helpers from src/util.h.</summary>
public static class MathUtil
{
    /// <summary>True if the value is NaN or absurdly large (SolveSpace's IsReasonable, which
    /// despite its name reports <em>un</em>reasonable values).</summary>
    /// <param name="x">The value to test.</param>
    public static bool IsUnreasonable(double x) => double.IsNaN(x) || x > 1e11 || x < -1e11;

    /// <summary>Clamp an index into [0, n).</summary>
    /// <param name="v">The index to wrap.</param>
    /// <param name="n">The length of the range.</param>
    /// <returns><paramref name="v"/> plus or minus a multiple of <paramref name="n"/>, in [0, n).</returns>
    public static int Wrap(int v, int n)
    {
        while (v >= n) v -= n;
        while (v < 0) v += n;
        return v;
    }

    /// <summary>Clamp a value into (0, n].</summary>
    /// <param name="v">The value to wrap.</param>
    /// <param name="n">The period.</param>
    /// <returns><paramref name="v"/> plus or minus a multiple of <paramref name="n"/>, in (0, n].</returns>
    public static double WrapNot0(double v, double n)
    {
        while (v > n) v -= n;
        while (v <= 0) v += n;
        return v;
    }

    /// <summary>Clamp a value into (-n/2, n/2].</summary>
    /// <param name="v">The value to wrap, typically an angle.</param>
    /// <param name="n">The period, typically 2π.</param>
    /// <returns><paramref name="v"/> plus or minus a multiple of <paramref name="n"/>, in (-n/2, n/2].</returns>
    public static double WrapSymmetric(double v, double n)
    {
        while (v > n / 2) v -= n;
        while (v <= -n / 2) v += n;
        return v;
    }
}
