using SolveSpace.Geometry;

namespace SolveSpace.Sketch.Solver;

/// <summary>The overall outcome of a solve.</summary>
public enum SolveResult
{
    /// <summary>Converged, and the constraints are independent.</summary>
    Okay,
    /// <summary>Newton's method did not converge; see <see cref="SolveReport.Bad"/>.</summary>
    DidntConverge,
    /// <summary>Converged, but some constraints are redundant (the Jacobian is rank-deficient).</summary>
    RedundantOkay,
    /// <summary>Did not converge, and the constraints are redundant or inconsistent.</summary>
    RedundantDidntConverge,
    /// <summary>The system has more than <see cref="ConstraintSystem.MaxUnknowns"/> equations.</summary>
    TooManyUnknowns,
}

/// <summary>Outcome of <see cref="ConstraintSystem.Solve"/>.</summary>
public sealed class SolveReport
{
    /// <summary>The overall outcome.</summary>
    public SolveResult Result { get; init; }

    /// <summary>Remaining degrees of freedom (unknowns minus Jacobian rank), or -1 if not
    /// computed.</summary>
    public int Dof { get; init; } = -1;

    /// <summary>Owners of equations that failed to converge, or of constraints whose removal
    /// would make an inconsistent system consistent.</summary>
    public IReadOnlyList<object> Bad { get; init; } = Array.Empty<object>();

    /// <summary><see langword="true"/> if the solve converged, whether or not some constraints are redundant.</summary>
    public bool Ok => Result is SolveResult.Okay or SolveResult.RedundantOkay;

    /// <summary>Formats the result, degrees of freedom and number of bad constraints.</summary>
    public override string ToString() => $"{Result}, dof={Dof}, bad={Bad.Count}";
}

/// <summary>
/// The constraint solver (src/system.cpp). Equations f(x) = 0 are linearized by symbolic
/// differentiation and solved by a modified Newton's method, taking the minimum-norm
/// least-squares step for under-constrained systems, with backtracking. Equations of the
/// form a - b = 0 are first solved by substitution, and equations with a single unknown
/// are solved on their own before the rest.
/// </summary>
public sealed class ConstraintSystem
{
    /// <summary>The solver converges all equations to within this. Must be much less than
    /// <see cref="Eps.Length"/>.</summary>
    public const double ConvergeTolerance = Eps.Length / 1e2;

    /// <summary>The largest number of equations that are solved together.</summary>
    public const int MaxUnknowns = 2048;

    private const double RankMagTolerance = 1e-8;

    /// <summary>The parameters of the system. Parameters not in this list are treated as constants.</summary>
    public readonly List<Param> Params = new();
    /// <summary>The equations of the system.</summary>
    public readonly List<Equation> Equations = new();

    /// <summary>Parameters the user is dragging: the solver prefers to move the others.</summary>
    public readonly HashSet<Param> Dragged = new();

    // The Jacobian for the subset of equations and unknowns being solved.
    private sealed class Mat
    {
        public List<Param> Param = new();
        public List<Equation> Eq = new();
        public int M, N;
        public Expr?[,] ASym = new Expr?[0, 0];
        public double[,] ANum = new double[0, 0];
        public Expr[] BSym = Array.Empty<Expr>();
        public double[] BNum = Array.Empty<double>();
        public double[] X = Array.Empty<double>();
    }

    private readonly Mat mat = new();
    private const int EqSubstituted = 20000, VarSubstituted = 10000;

    /// <summary>Creates a parameter and adds it to the system.</summary>
    /// <param name="value">The initial value.</param>
    /// <param name="name">An optional name.</param>
    public Param AddParam(double value, string? name = null)
    {
        var p = new Param(value, name);
        Params.Add(p);
        return p;
    }

    /// <summary>Adds an existing parameter to the system.</summary>
    /// <param name="p">The parameter.</param>
    public Param AddParam(Param p)
    {
        Params.Add(p);
        return p;
    }

    /// <summary>Adds the equation <paramref name="e"/> = 0 to the system.</summary>
    /// <param name="e">The left-hand side.</param>
    /// <param name="owner">The constraint that produced the equation, reported if it fails.</param>
    public Equation AddEquation(Expr e, object? owner = null)
    {
        var eq = new Equation(e, owner);
        Equations.Add(eq);
        return eq;
    }

    private bool IsDragged(Param p) => Dragged.Contains(p);

    // The set of Params, rebuilt at the start of each solve.
    private HashSet<Param> ownParams = new();

    private bool IsUnknown(Param p) => !p.Known && p.Tag != VarSubstituted && ownParams.Contains(p);

    // ---- Jacobian -------------------------------------------------------------------

    private bool WriteJacobian(int tag)
    {
        mat.Eq = Equations.Where(e => e.Tag == tag).ToList();
        if (mat.Eq.Count >= MaxUnknowns) return false;
        mat.M = mat.Eq.Count;

        mat.Param = Params.Where(p => p.Tag == tag && !p.Known).ToList();
        mat.N = mat.Param.Count;
        var paramToIndex = new Dictionary<Param, int>();
        for (int j = 0; j < mat.N; j++) paramToIndex[mat.Param[j]] = j;

        mat.ASym = new Expr?[mat.M, mat.N];
        mat.BSym = new Expr[mat.M];
        for (int i = 0; i < mat.M; i++)
        {
            // Known params and params that are not ours become constants.
            Expr f = mat.Eq[i].E.FoldConstants(p => p.Known || !ownParams.Contains(p));

            var used = new HashSet<Param>();
            f.ParamsUsed(used);
            foreach (Param p in used)
            {
                if (!paramToIndex.TryGetValue(p, out int j)) continue;
                Expr pd = f.PartialWrt(p).FoldConstants();
                if (pd.IsZeroConst()) continue;
                mat.ASym[i, j] = pd;
            }
            mat.BSym[i] = f;
        }
        return true;
    }

    private void EvalJacobian()
    {
        mat.ANum = new double[mat.M, mat.N];
        for (int i = 0; i < mat.M; i++)
        {
            for (int j = 0; j < mat.N; j++)
            {
                mat.ANum[i, j] = mat.ASym[i, j]?.Eval() ?? 0.0;
            }
        }
    }

    // ---- Linear algebra (dense) ------------------------------------------------------

    /// <summary>Rank of a matrix by Gaussian elimination with full row pivoting.</summary>
    private static int CalculateRank(double[,] a0, int m, int n)
    {
        var a = (double[,])a0.Clone();
        int rank = 0;
        var rowUsed = new bool[m];
        for (int col = 0; col < n && rank < m; col++)
        {
            int best = -1;
            double bestMag = RankMagTolerance;
            for (int r = 0; r < m; r++)
            {
                if (rowUsed[r]) continue;
                if (Math.Abs(a[r, col]) > bestMag)
                {
                    bestMag = Math.Abs(a[r, col]);
                    best = r;
                }
            }
            if (best < 0) continue;
            rowUsed[best] = true;
            rank++;
            for (int r = 0; r < m; r++)
            {
                if (rowUsed[r]) continue;
                double f = a[r, col] / a[best, col];
                if (f == 0) continue;
                for (int c = col; c < n; c++) a[r, c] -= f * a[best, c];
            }
        }
        return rank;
    }

    private int CalculateRank() => mat.M == 0 || mat.N == 0 ? 0 : CalculateRank(mat.ANum, mat.M, mat.N);

    private bool TestRank(out int dof)
    {
        EvalJacobian();
        int jacobianRank = CalculateRank();
        dof = mat.N - jacobianRank;
        return jacobianRank == mat.M;
    }

    /// <summary>Solve the square system A x = b by Gaussian elimination with partial
    /// pivoting. Singular directions (tiny pivots) get zero.</summary>
    private static bool SolveLinearSystem(double[,] a0, double[] b0, int n, out double[] x)
    {
        var a = (double[,])a0.Clone();
        var b = (double[])b0.Clone();
        x = new double[n];

        // Gaussian elimination, with partial pivoting.
        for (int i = 0; i < n; i++)
        {
            int imax = i;
            double max = 0;
            for (int ip = i; ip < n; ip++)
            {
                if (Math.Abs(a[ip, i]) > max)
                {
                    imax = ip;
                    max = Math.Abs(a[ip, i]);
                }
            }
            // Don't give up on a singular matrix; just skip that column.
            if (max < 1e-20) continue;

            if (imax != i)
            {
                for (int jp = 0; jp < n; jp++) (a[i, jp], a[imax, jp]) = (a[imax, jp], a[i, jp]);
                (b[i], b[imax]) = (b[imax], b[i]);
            }

            for (int ip = i + 1; ip < n; ip++)
            {
                double temp = a[ip, i] / a[i, i];
                for (int jp = i; jp < n; jp++) a[ip, jp] -= temp * a[i, jp];
                b[ip] -= temp * b[i];
            }
        }

        // Back-substitution.
        for (int i = n - 1; i >= 0; i--)
        {
            if (Math.Abs(a[i, i]) < 1e-20) continue;
            double temp = b[i];
            for (int j = n - 1; j > i; j--) temp -= x[j] * a[i, j];
            x[i] = temp / a[i, i];
        }
        return x.All(v => !double.IsNaN(v));
    }

    /// <summary>The minimum-norm solution of A x = B, x = A' (A A')^-1 B, with dragged
    /// parameters weighted so the solver prefers to move the others.</summary>
    private bool SolveLeastSquares()
    {
        // Scale the columns; this weights the parameters for the least squares solve.
        var scale = new double[mat.N];
        for (int c = 0; c < mat.N; c++) scale[c] = IsDragged(mat.Param[c]) ? 1 / 20.0 : 1;

        for (int r = 0; r < mat.M; r++)
            for (int c = 0; c < mat.N; c++)
                mat.ANum[r, c] *= scale[c];

        mat.X = new double[mat.N];
        if (mat.M == 0 || mat.N == 0) return true;

        // Write A*A'
        var aat = new double[mat.M, mat.M];
        for (int r = 0; r < mat.M; r++)
        {
            for (int c = 0; c < mat.M; c++)
            {
                double sum = 0;
                for (int i = 0; i < mat.N; i++) sum += mat.ANum[r, i] * mat.ANum[c, i];
                aat[r, c] = sum;
            }
        }

        if (!SolveLinearSystem(aat, mat.BNum, mat.M, out double[] z)) return false;

        // Back out the original solution, x = A' z.
        for (int c = 0; c < mat.N; c++)
        {
            double sum = 0;
            for (int i = 0; i < mat.M; i++) sum += mat.ANum[i, c] * z[i];
            mat.X[c] = sum * scale[c];
        }
        return true;
    }

    private double ResidualSquaredNorm() => mat.BNum.Sum(v => v * v);

    private bool NewtonSolve()
    {
        mat.BNum = new double[mat.M];
        for (int i = 0; i < mat.M; i++) mat.BNum[i] = mat.BSym[i].Eval();

        var prevVal = new double[mat.N];

        // Take the Newton step J(x_n) (x_{n+1} - x_n) = -F(x_n), scaled by relax, and
        // re-evaluate. Returns false if that took us somewhere clearly useless.
        bool TakeStep(double relax)
        {
            for (int k = 0; k < mat.N; k++)
            {
                mat.Param[k].Value = prevVal[k] - relax * mat.X[k];
                if (MathUtil.IsUnreasonable(mat.Param[k].Value)) return false;
            }
            for (int k = 0; k < mat.M; k++)
            {
                mat.BNum[k] = mat.BSym[k].Eval();
                if (MathUtil.IsUnreasonable(mat.BNum[k])) return false;
            }
            return true;
        }

        int iter = 0;
        bool converged = false;
        do
        {
            EvalJacobian();
            if (!SolveLeastSquares()) break;

            for (int i = 0; i < mat.N; i++) prevVal[i] = mat.Param[i].Value;
            double err = ResidualSquaredNorm();

            // The step is a descent direction for |F|^2, so if the full step makes things
            // worse, a short enough step along it makes them better: backtrack.
            bool accepted = false;
            double relax = 1.0;
            for (int tries = 0; tries < 8 && !accepted; tries++, relax /= 2)
            {
                accepted = TakeStep(relax) && ResidualSquaredNorm() < err;
            }
            if (!accepted && !TakeStep(1.0))
            {
                // Very bad, and clearly not convergent
                return false;
            }

            converged = mat.BNum.All(v => Math.Abs(v) <= ConvergeTolerance);
        } while (iter++ < 50 && !converged);

        return converged;
    }

    // ---- Substitution ----------------------------------------------------------------

    /// <summary>
    /// Where an equation is p - q = 0 for two unknowns, eliminate p by substituting q
    /// everywhere (keeping dragged parameters). Returns the substitution map.
    /// </summary>
    private Dictionary<Param, Param> SolveBySubstitution()
    {
        // Union-find over parameters.
        var parent = new Dictionary<Param, Param>();
        Param Find(Param p)
        {
            while (parent.TryGetValue(p, out Param? q) && q != p) p = q;
            return p;
        }

        foreach (Equation teq in Equations)
        {
            Expr tex = teq.E;
            if (tex.Operation != Expr.Op.Minus ||
                tex.A!.Operation != Expr.Op.Param || tex.B!.Operation != Expr.Op.Param) continue;

            Param sub = tex.A.Parameter!, by = tex.B.Parameter!;
            // Only substitute unknowns of this system.
            if (!ownParams.Contains(sub) || !ownParams.Contains(by) || sub.Known || by.Known) continue;

            Param rs = Find(sub), rb = Find(by);
            if (rs != rb)
            {
                // If the last substitution of `sub` is dragged, keep it.
                if (IsDragged(rs)) (rs, rb) = (rb, rs);
                parent[rs] = rb;
            }
            teq.Tag = EqSubstituted;
        }

        var subMap = new Dictionary<Param, Param>();
        foreach (Param p in parent.Keys)
        {
            Param r = Find(p);
            if (r != p)
            {
                subMap[p] = r;
                p.Tag = VarSubstituted;
            }
        }

        if (subMap.Count > 0)
        {
            foreach (Equation e in Equations) e.E = e.E.Substitute(subMap);
        }
        return subMap;
    }

    // ---- Driver ----------------------------------------------------------------------

    /// <summary>
    /// Solve the system. Known parameters are held fixed; on success every unknown holds
    /// its solved value.
    /// </summary>
    /// <param name="findBad">If the system is inconsistent, find which equation owners,
    /// removed alone, would fix it (slow for big systems).</param>
    /// <param name="findFree">Mark parameters that could still move freely.</param>
    /// <returns>The result, the remaining degrees of freedom and any bad constraints.</returns>
    public SolveReport Solve(bool findBad = true, bool findFree = false)
    {
        // Keep the original equations, since substitution rewrites them.
        var original = Equations.Select(e => e.E).ToList();
        try
        {
            return SolveInner(findBad, findFree);
        }
        finally
        {
            for (int i = 0; i < Equations.Count; i++) Equations[i].E = original[i];
            foreach (Param p in Params) p.Tag = 0;
            foreach (Equation e in Equations) e.Tag = 0;
        }
    }

    private SolveReport SolveInner(bool findBad, bool findFree)
    {
        ownParams = new HashSet<Param>(Params);
        foreach (Param p in Params) p.Tag = 0;
        foreach (Equation e in Equations) e.Tag = 0;

        Dictionary<Param, Param> subMap = SolveBySubstitution();

        // Before solving the big system, solve any equations that are soluble alone.
        int alone = 1;
        foreach (Equation e in Equations)
        {
            if (e.Tag != 0) continue;
            Param? p = e.E.ReferencedParam(IsUnknown, out bool multiple);
            if (p == null || multiple) continue;
            if (p.Tag != 0) continue; // let rank test catch inconsistency

            e.Tag = alone;
            p.Tag = alone;
            WriteJacobian(alone);
            if (!NewtonSolve())
            {
                return DidntConverge(rankOk: true, dof: -1);
            }
            alone++;
        }

        // Now the rest, as one big system, with a rank test that tells us if it is
        // inconsistently constrained.
        if (!WriteJacobian(0)) return new SolveReport { Result = SolveResult.TooManyUnknowns };

        bool rankOk = TestRank(out int dof);
        if (!NewtonSolve()) return DidntConverge(rankOk, dof);

        rankOk = TestRank(out dof);
        var bad = new List<object>();
        if (!rankOk)
        {
            if (findBad) bad = FindWhichToRemoveToFixJacobian();
        }
        else if (findFree)
        {
            MarkParamsFree();
        }

        // Write substituted parameters back.
        foreach (var (p, by) in subMap) p.Value = by.Value;

        return new SolveReport
        {
            Result = rankOk ? SolveResult.Okay : SolveResult.RedundantOkay,
            Dof = dof,
            Bad = bad,
        };
    }

    private SolveReport DidntConverge(bool rankOk, int dof)
    {
        var bad = new List<object>();
        for (int i = 0; i < mat.Eq.Count && i < mat.BNum.Length; i++)
        {
            if (Math.Abs(mat.BNum[i]) > ConvergeTolerance || MathUtil.IsUnreasonable(mat.BNum[i]))
            {
                object? owner = mat.Eq[i].Owner;
                if (owner != null && !bad.Contains(owner)) bad.Add(owner);
            }
        }
        return new SolveReport
        {
            Result = rankOk ? SolveResult.DidntConverge : SolveResult.RedundantDidntConverge,
            Dof = dof,
            Bad = bad,
        };
    }

    /// <summary>Try removing each constraint's equations in turn; any whose removal makes
    /// the Jacobian of the whole system (not just what was left after solving equations
    /// alone) full rank is reported.</summary>
    private List<object> FindWhichToRemoveToFixJacobian()
    {
        var bad = new List<object>();
        var owners = Equations.Select(e => e.Owner).Where(o => o != null).Distinct().ToList();
        var savedEq = Equations.Select(e => e.Tag).ToList();
        var savedParam = Params.Select(p => p.Tag).ToList();

        // Everything that was not eliminated by substitution goes back into one system.
        foreach (Param p in Params)
        {
            if (p.Tag != VarSubstituted) p.Tag = 0;
        }

        foreach (object? owner in owners)
        {
            // Equations from this owner get a tag that excludes them.
            for (int i = 0; i < Equations.Count; i++)
            {
                Equations[i].Tag = savedEq[i] == EqSubstituted ? EqSubstituted
                                 : Equations[i].Owner == owner ? -1 : 0;
            }
            WriteJacobian(0);
            EvalJacobian();
            if (CalculateRank() == mat.M) bad.Add(owner!);
        }

        for (int i = 0; i < Equations.Count; i++) Equations[i].Tag = savedEq[i];
        for (int i = 0; i < Params.Count; i++) Params[i].Tag = savedParam[i];
        WriteJacobian(0);
        return bad;
    }

    /// <summary>A parameter is free if adding an equation fixing it keeps the Jacobian full
    /// rank.</summary>
    private void MarkParamsFree()
    {
        foreach (Param p in Params) p.Free = false;
        foreach (Param p in Params)
        {
            if (p.Known || p.Tag != 0) continue;
            var eq = new Equation(Expr.From(p) - p.Value) { Tag = 0 };
            Equations.Add(eq);
            WriteJacobian(0);
            EvalJacobian();
            p.Free = CalculateRank() == mat.M;
            Equations.Remove(eq);
        }
        WriteJacobian(0);
    }
}
