namespace SolveSpace.Geometry;

/// <summary>
/// Bernstein basis polynomials of degree 0..3 and their first and second derivatives,
/// evaluated from precomputed power-basis coefficients (src/srf/ratpoly.cpp).
/// </summary>
public static class Bernstein
{
    // indexed by [degree][k][exponent]
    private static readonly double[,,] Coeff =
    {
        { { 1.0, 0.0, 0.0, 0.0 },  { 1.0, 0.0, 0.0, 0.0 }, { 1.0, 0.0, 0.0, 0.0 }, { 1.0, 0.0, 0.0, 0.0 } },
        { { 1.0, -1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0, 0.0 } },
        { { 1.0, -2.0, 1.0, 0.0 }, { 0.0, 2.0, -2.0, 0.0 }, { 0.0, 0.0, 1.0, 0.0 }, { 0.0, 0.0, 0.0, 0.0 } },
        { { 1.0, -3.0, 3.0, -1.0 }, { 0.0, 3.0, -6.0, 3.0 }, { 0.0, 0.0, 3.0, -3.0 }, { 0.0, 0.0, 0.0, 1.0 } },
    };

    private static readonly double[,,] DerivCoeff =
    {
        { { 0.0, 0.0, 0.0 },   { 0.0, 0.0, 0.0 },    { 0.0, 0.0, 0.0 },   { 0.0, 0.0, 0.0 } },
        { { -1.0, 0.0, 0.0 },  { 1.0, 0.0, 0.0 },    { 0.0, 0.0, 0.0 },   { 0.0, 0.0, 0.0 } },
        { { -2.0, 2.0, 0.0 },  { 2.0, -4.0, 0.0 },   { 0.0, 2.0, 0.0 },   { 0.0, 0.0, 0.0 } },
        { { -3.0, 6.0, -3.0 }, { 3.0, -12.0, 9.0 },  { 0.0, 6.0, -9.0 },  { 0.0, 0.0, 3.0 } },
    };

    private static readonly double[,,] SecondDerivCoeff =
    {
        { { 0.0, 0.0 },  { 0.0, 0.0 },    { 0.0, 0.0 },   { 0.0, 0.0 } },
        { { 0.0, 0.0 },  { 0.0, 0.0 },    { 0.0, 0.0 },   { 0.0, 0.0 } },
        { { 2.0, 0.0 },  { -4.0, 0.0 },   { 2.0, 0.0 },   { 0.0, 0.0 } },
        { { 6.0, -6.0 }, { -12.0, 18.0 }, { 6.0, -18.0 }, { 0.0, 6.0 } },
    };

    /// <summary>Evaluates the Bernstein basis polynomial B<sub>k,deg</sub>(t).</summary>
    /// <param name="k">Index of the basis polynomial, 0..<paramref name="deg"/>.</param>
    /// <param name="deg">Degree of the basis, 0..3.</param>
    /// <param name="t">Parameter, usually in [0, 1].</param>
    /// <returns>The value of the basis polynomial at <paramref name="t"/>.</returns>
    public static double Value(int k, int deg, double t) =>
        (((Coeff[deg, k, 3] * t + Coeff[deg, k, 2]) * t) + Coeff[deg, k, 1]) * t + Coeff[deg, k, 0];

    /// <summary>Evaluates the first derivative of B<sub>k,deg</sub> with respect to t.</summary>
    /// <param name="k">Index of the basis polynomial, 0..<paramref name="deg"/>.</param>
    /// <param name="deg">Degree of the basis, 0..3.</param>
    /// <param name="t">Parameter, usually in [0, 1].</param>
    /// <returns>dB<sub>k,deg</sub>/dt at <paramref name="t"/>.</returns>
    public static double Derivative(int k, int deg, double t) =>
        ((DerivCoeff[deg, k, 2] * t) + DerivCoeff[deg, k, 1]) * t + DerivCoeff[deg, k, 0];

    /// <summary>Evaluates the second derivative of B<sub>k,deg</sub> with respect to t.</summary>
    /// <param name="k">Index of the basis polynomial, 0..<paramref name="deg"/>.</param>
    /// <param name="deg">Degree of the basis, 0..3.</param>
    /// <param name="t">Parameter, usually in [0, 1].</param>
    /// <returns>d²B<sub>k,deg</sub>/dt² at <paramref name="t"/>.</returns>
    public static double SecondDerivative(int k, int deg, double t) =>
        (SecondDerivCoeff[deg, k, 1] * t) + SecondDerivCoeff[deg, k, 0];
}
