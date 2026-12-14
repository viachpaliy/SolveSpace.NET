using System.Globalization;
using SolveSpace.Geometry;

namespace SolveSpace.Sketch.Solver;

/// <summary>
/// A symbolic expression in the parameters, with exact partial derivatives
/// (src/expr.h, src/expr.cpp). Expressions are immutable trees.
/// </summary>
public sealed class Expr
{
    /// <summary>The kind of an expression node.</summary>
    public enum Op
    {
        /// <summary>A reference to a <see cref="Solver.Param"/>.</summary>
        Param,
        /// <summary>A numeric constant.</summary>
        Constant,
        /// <summary>A + B.</summary>
        Plus,
        /// <summary>A - B.</summary>
        Minus,
        /// <summary>A * B.</summary>
        Times,
        /// <summary>A / B.</summary>
        Div,
        /// <summary>-A.</summary>
        Negate,
        /// <summary>The square root of A.</summary>
        Sqrt,
        /// <summary>A squared.</summary>
        Square,
        /// <summary>The sine of A (radians).</summary>
        Sin,
        /// <summary>The cosine of A (radians).</summary>
        Cos,
        /// <summary>The arcsine of A, in radians.</summary>
        ASin,
        /// <summary>The arccosine of A, in radians.</summary>
        ACos,
    }

    /// <summary>The kind of this node.</summary>
    public Op Operation { get; private init; }
    /// <summary>The first (or only) operand; <see langword="null"/> for leaves.</summary>
    public Expr? A { get; private init; }
    /// <summary>The second operand of a binary operation; otherwise <see langword="null"/>.</summary>
    public Expr? B { get; private init; }
    /// <summary>The parameter of an <see cref="Op.Param"/> node; otherwise <see langword="null"/>.</summary>
    public Param? Parameter { get; private init; }
    /// <summary>The value of an <see cref="Op.Constant"/> node.</summary>
    public double V { get; private init; }

    private Expr() { }

    /// <summary>The constant 0.</summary>
    public static readonly Expr Zero = new() { Operation = Op.Constant, V = 0 };
    /// <summary>The constant 1.</summary>
    public static readonly Expr One = new() { Operation = Op.Constant, V = 1 };

    /// <summary>A constant expression.</summary>
    /// <param name="v">The value.</param>
    public static Expr From(double v) => v switch
    {
        0.0 => Zero,
        1.0 => One,
        _ => new Expr { Operation = Op.Constant, V = v },
    };

    /// <summary>An expression that refers to a parameter.</summary>
    /// <param name="p">The parameter.</param>
    public static Expr From(Param p) => new() { Operation = Op.Param, Parameter = p };

    private Expr AnyOp(Op op, Expr? b = null) => new() { Operation = op, A = this, B = b };

    /// <summary>this + b.</summary>
    public Expr Plus(Expr b) => AnyOp(Op.Plus, b);
    /// <summary>this - b.</summary>
    public Expr Minus(Expr b) => AnyOp(Op.Minus, b);
    /// <summary>this * b.</summary>
    public Expr Times(Expr b) => AnyOp(Op.Times, b);
    /// <summary>this / b.</summary>
    public Expr Div(Expr b) => AnyOp(Op.Div, b);
    /// <summary>-this.</summary>
    public Expr Negate() => AnyOp(Op.Negate);
    /// <summary>The square root of this.</summary>
    public Expr Sqrt() => AnyOp(Op.Sqrt);
    /// <summary>This squared.</summary>
    public Expr Square() => AnyOp(Op.Square);
    /// <summary>The sine of this.</summary>
    public Expr Sin() => AnyOp(Op.Sin);
    /// <summary>The cosine of this.</summary>
    public Expr Cos() => AnyOp(Op.Cos);
    /// <summary>The arcsine of this.</summary>
    public Expr ASin() => AnyOp(Op.ASin);
    /// <summary>The arccosine of this.</summary>
    public Expr ACos() => AnyOp(Op.ACos);

    /// <summary>Builds a + b.</summary>
    public static Expr operator +(Expr a, Expr b) => a.Plus(b);
    /// <summary>Builds a - b.</summary>
    public static Expr operator -(Expr a, Expr b) => a.Minus(b);
    /// <summary>Builds a * b.</summary>
    public static Expr operator *(Expr a, Expr b) => a.Times(b);
    /// <summary>Builds a / b.</summary>
    public static Expr operator /(Expr a, Expr b) => a.Div(b);
    /// <summary>Builds -a.</summary>
    public static Expr operator -(Expr a) => a.Negate();
    /// <summary>Builds a + b with a constant b.</summary>
    public static Expr operator +(Expr a, double b) => a.Plus(From(b));
    /// <summary>Builds a - b with a constant b.</summary>
    public static Expr operator -(Expr a, double b) => a.Minus(From(b));
    /// <summary>Builds a * b with a constant b.</summary>
    public static Expr operator *(Expr a, double b) => a.Times(From(b));
    /// <summary>Builds a * b with a constant a.</summary>
    public static Expr operator *(double a, Expr b) => From(a).Times(b);
    /// <summary>Builds a / b with a constant b.</summary>
    public static Expr operator /(Expr a, double b) => a.Div(From(b));
    /// <summary>Converts a number to a constant expression.</summary>
    public static implicit operator Expr(double v) => From(v);

    /// <summary>The number of operands of this node: 0, 1 or 2.</summary>
    public int Children() => Operation switch
    {
        Op.Param or Op.Constant => 0,
        Op.Plus or Op.Minus or Op.Times or Op.Div => 2,
        _ => 1,
    };

    /// <summary>The total number of nodes in the tree.</summary>
    public int Nodes() => Children() switch
    {
        0 => 1,
        1 => 1 + A!.Nodes(),
        _ => 1 + A!.Nodes() + B!.Nodes(),
    };

    /// <summary>Evaluates the expression with the current parameter values.</summary>
    /// <exception cref="InvalidOperationException">The tree contains an unknown operation.</exception>
    public double Eval() => Operation switch
    {
        Op.Param => Parameter!.Value,
        Op.Constant => V,
        Op.Plus => A!.Eval() + B!.Eval(),
        Op.Minus => A!.Eval() - B!.Eval(),
        Op.Times => A!.Eval() * B!.Eval(),
        Op.Div => A!.Eval() / B!.Eval(),
        Op.Negate => -A!.Eval(),
        Op.Sqrt => Math.Sqrt(A!.Eval()),
        Op.Square => Square(A!.Eval()),
        Op.Sin => Math.Sin(A!.Eval()),
        Op.Cos => Math.Cos(A!.Eval()),
        Op.ACos => Math.Acos(A!.Eval()),
        Op.ASin => Math.Asin(A!.Eval()),
        _ => throw new InvalidOperationException("Unexpected operation"),
    };

    private static double Square(double r) => r * r;

    /// <summary>The symbolic partial derivative with respect to p.</summary>
    /// <param name="p">The parameter to differentiate with respect to.</param>
    /// <returns>A new, unsimplified expression; see <see cref="FoldConstants"/>.</returns>
    public Expr PartialWrt(Param p)
    {
        switch (Operation)
        {
            case Op.Param: return From(ReferenceEquals(Parameter, p) ? 1 : 0);
            case Op.Constant: return Zero;
            case Op.Plus: return A!.PartialWrt(p).Plus(B!.PartialWrt(p));
            case Op.Minus: return A!.PartialWrt(p).Minus(B!.PartialWrt(p));
            case Op.Times:
            {
                Expr da = A!.PartialWrt(p), db = B!.PartialWrt(p);
                return A.Times(db).Plus(B.Times(da));
            }
            case Op.Div:
            {
                Expr da = A!.PartialWrt(p), db = B!.PartialWrt(p);
                return da.Times(B).Minus(A.Times(db)).Div(B.Square());
            }
            case Op.Sqrt: return From(0.5).Div(A!.Sqrt()).Times(A.PartialWrt(p));
            case Op.Square: return From(2.0).Times(A!).Times(A!.PartialWrt(p));
            case Op.Negate: return A!.PartialWrt(p).Negate();
            case Op.Sin: return A!.Cos().Times(A.PartialWrt(p));
            case Op.Cos: return A!.Sin().Times(A.PartialWrt(p)).Negate();
            case Op.ASin:
                return From(1).Div(From(1).Minus(A!.Square()).Sqrt()).Times(A.PartialWrt(p));
            case Op.ACos:
                return From(-1).Div(From(1).Minus(A!.Square()).Sqrt()).Times(A.PartialWrt(p));
            default:
                throw new InvalidOperationException("Unexpected operation");
        }
    }

    /// <summary>Adds every parameter the expression refers to to <paramref name="list"/>.</summary>
    public void ParamsUsed(ISet<Param> list)
    {
        if (Operation == Op.Param)
        {
            list.Add(Parameter!);
            return;
        }
        int c = Children();
        if (c >= 1) A!.ParamsUsed(list);
        if (c >= 2) B!.ParamsUsed(list);
    }

    /// <summary>Tests whether the expression refers to <paramref name="p"/>.</summary>
    public bool DependsOn(Param p) => Operation == Op.Param
        ? ReferenceEquals(Parameter, p)
        : Children() switch
        {
            1 => A!.DependsOn(p),
            2 => A!.DependsOn(p) || B!.DependsOn(p),
            _ => false,
        };

    /// <summary>Tests whether this is the constant 0.</summary>
    public bool IsZeroConst() => Operation == Op.Constant && V == 0.0;

    private static bool Tol(double a, double b) => Math.Abs(a - b) < 0.001;

    /// <summary>
    /// Simplify: evaluate constant subtrees and drop x+0, x*1, x*0. Parameters for which
    /// <paramref name="isConstant"/> returns true are replaced by their values first.
    /// </summary>
    /// <param name="isConstant">Selects parameters to treat as constants; <see langword="null"/> for none.</param>
    public Expr FoldConstants(Func<Param, bool>? isConstant = null)
    {
        switch (Operation)
        {
            case Op.Param:
                return isConstant != null && isConstant(Parameter!) ? From(Parameter!.Value) : this;
            case Op.Constant:
                return this;

            case Op.Plus:
            case Op.Minus:
            case Op.Times:
            case Op.Div:
            {
                Expr a = A!.FoldConstants(isConstant), b = B!.FoldConstants(isConstant);
                var n = new Expr { Operation = Operation, A = a, B = b };
                // If both ops are known, then we can evaluate immediately
                if (a.Operation == Op.Constant && b.Operation == Op.Constant) return From(n.Eval());
                // x + 0 = 0 + x = x
                if (Operation == Op.Plus && b.Operation == Op.Constant && Tol(b.V, 0)) return a;
                if (Operation == Op.Plus && a.Operation == Op.Constant && Tol(a.V, 0)) return b;
                // 1*x = x*1 = x
                if (Operation == Op.Times && b.Operation == Op.Constant && Tol(b.V, 1)) return a;
                if (Operation == Op.Times && a.Operation == Op.Constant && Tol(a.V, 1)) return b;
                // 0*x = x*0 = 0
                if (Operation == Op.Times && b.Operation == Op.Constant && Tol(b.V, 0)) return Zero;
                if (Operation == Op.Times && a.Operation == Op.Constant && Tol(a.V, 0)) return Zero;
                return n;
            }

            default:
            {
                Expr a = A!.FoldConstants(isConstant);
                var n = new Expr { Operation = Operation, A = a };
                return a.Operation == Op.Constant ? From(n.Eval()) : n;
            }
        }
    }

    /// <summary>Replace parameters according to the map.</summary>
    /// <param name="map">For each parameter to replace, the parameter to replace it by.</param>
    public Expr Substitute(IReadOnlyDictionary<Param, Param> map)
    {
        if (Operation == Op.Param)
            return map.TryGetValue(Parameter!, out Param? by) ? From(by) : this;
        return Children() switch
        {
            0 => this,
            1 => new Expr { Operation = Operation, A = A!.Substitute(map) },
            _ => new Expr { Operation = Operation, A = A!.Substitute(map), B = B!.Substitute(map) },
        };
    }

    /// <summary>
    /// The only unknown parameter this depends on, or null with <paramref name="multiple"/>
    /// false if none, or null with <paramref name="multiple"/> true if several.
    /// </summary>
    /// <param name="isUnknown">Selects the parameters that count as unknowns.</param>
    /// <param name="multiple">Set to <see langword="true"/> if the expression depends on more than one unknown.</param>
    public Param? ReferencedParam(Func<Param, bool> isUnknown, out bool multiple)
    {
        var set = new HashSet<Param>();
        ParamsUsed(set);
        set.RemoveWhere(p => !isUnknown(p));
        multiple = set.Count > 1;
        return set.Count == 1 ? set.First() : null;
    }

    /// <summary>Formats the expression in fully parenthesized infix notation.</summary>
    public override string ToString()
    {
        string c(Expr e) => e.ToString();
        return Operation switch
        {
            Op.Param => Parameter!.Name,
            Op.Constant => V.ToString("G6", CultureInfo.InvariantCulture),
            Op.Plus => $"({c(A!)} + {c(B!)})",
            Op.Minus => $"({c(A!)} - {c(B!)})",
            Op.Times => $"({c(A!)} * {c(B!)})",
            Op.Div => $"({c(A!)} / {c(B!)})",
            Op.Negate => $"(-{c(A!)})",
            Op.Sqrt => $"sqrt({c(A!)})",
            Op.Square => $"square({c(A!)})",
            Op.Sin => $"sin({c(A!)})",
            Op.Cos => $"cos({c(A!)})",
            Op.ASin => $"asin({c(A!)})",
            Op.ACos => $"acos({c(A!)})",
            _ => "?",
        };
    }
}

/// <summary>A 3-vector of expressions (src/expr.cpp, ExprVector).</summary>
public readonly struct ExprVector
{
    /// <summary>The components.</summary>
    public readonly Expr X, Y, Z;

    /// <summary>Creates a vector from its components.</summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public ExprVector(Expr x, Expr y, Expr z) { X = x; Y = y; Z = z; }

    /// <summary>A vector of constants.</summary>
    public static ExprVector From(Vector v) => new(Expr.From(v.X), Expr.From(v.Y), Expr.From(v.Z));
    /// <summary>A vector of parameter references.</summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public static ExprVector From(Param x, Param y, Param z) => new(x, y, z);

    /// <summary>Component-wise difference.</summary>
    public ExprVector Minus(ExprVector b) => new(X - b.X, Y - b.Y, Z - b.Z);
    /// <summary>Component-wise sum.</summary>
    public ExprVector Plus(ExprVector b) => new(X + b.X, Y + b.Y, Z + b.Z);
    /// <summary>Dot product.</summary>
    public Expr Dot(ExprVector b) => X * b.X + Y * b.Y + Z * b.Z;

    /// <summary>Cross product.</summary>
    public ExprVector Cross(ExprVector b) => new(
        Y * b.Z - Z * b.Y,
        Z * b.X - X * b.Z,
        X * b.Y - Y * b.X);

    /// <summary>Each component multiplied by <paramref name="s"/>.</summary>
    public ExprVector ScaledBy(Expr s) => new(X * s, Y * s, Z * s);
    /// <summary>The length of the vector.</summary>
    public Expr Magnitude() => (X.Square() + Y.Square() + Z.Square()).Sqrt();
    /// <summary>This vector scaled to length <paramref name="s"/>.</summary>
    public ExprVector WithMagnitude(Expr s) => ScaledBy(s / Magnitude());
    /// <summary>Evaluates the components with the current parameter values.</summary>
    public Vector Eval() => new(X.Eval(), Y.Eval(), Z.Eval());
}
