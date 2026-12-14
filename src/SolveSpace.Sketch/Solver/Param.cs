namespace SolveSpace.Sketch.Solver;

/// <summary>
/// An unknown of the constraint system (src/sketch.h, class Param). A known parameter is
/// treated as a constant when solving.
/// </summary>
public sealed class Param
{
    private static int nextId;

    /// <summary>A unique identifier, assigned in order of creation.</summary>
    public int Id { get; }
    /// <summary>A name used when formatting expressions; defaults to <c>p</c> followed by <see cref="Id"/>.</summary>
    public string Name { get; set; }
    /// <summary>The current value: the initial guess before solving, the solution after.</summary>
    public double Value { get; set; }

    /// <summary>Fixed: the solver will not change it.</summary>
    public bool Known { get; set; }

    /// <summary>After solving with free-parameter analysis: the value could still move
    /// without violating any constraint.</summary>
    public bool Free { get; internal set; }

    internal int Tag;

    /// <summary>Creates a parameter.</summary>
    /// <param name="value">The initial value.</param>
    /// <param name="name">An optional name; <see langword="null"/> for an automatic one.</param>
    public Param(double value, string? name = null)
    {
        Id = Interlocked.Increment(ref nextId);
        Value = value;
        Name = name ?? $"p{Id}";
    }

    /// <summary>Converts the parameter to an expression that refers to it.</summary>
    public static implicit operator Expr(Param p) => Expr.From(p);

    /// <summary>Formats the name and value, marking known parameters.</summary>
    public override string ToString() => $"{Name}={Value:G6}{(Known ? " (known)" : "")}";
}

/// <summary>An equation, expr = 0, optionally tagged with the constraint that made it.</summary>
public sealed class Equation
{
    /// <summary>The left-hand side; the equation is <c>E = 0</c>.</summary>
    public Expr E;
    /// <summary>
    /// The constraint (or any object) that produced the equation; reported in
    /// <see cref="SolveReport.Bad"/> when the equation fails or is redundant.
    /// </summary>
    public object? Owner;
    internal int Tag;

    /// <summary>Creates the equation <paramref name="e"/> = 0.</summary>
    /// <param name="e">The left-hand side.</param>
    /// <param name="owner">The constraint that produced the equation, if any.</param>
    public Equation(Expr e, object? owner = null)
    {
        E = e;
        Owner = owner;
    }

    /// <summary>Formats the equation as <c>E = 0</c>.</summary>
    public override string ToString() => $"{E} = 0";
}
