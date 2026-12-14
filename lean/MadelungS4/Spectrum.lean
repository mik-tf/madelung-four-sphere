/-!
# Module 4: the mu-deformed spectrum (Theorem B, spectral part)

The radial problem for the deformed weight reduces (Poschl-Teller / Gegenbauer) to the ladder
`s = n_r + kappa_l` with `kappa_l = (2l+1)/(2 mu)` and `Z = (2 mu^2 / R) s (s+1)`.
Everything here is exact rational algebra; the analytic factorisation step is not re-proved.
mu is a rational number (the paper's tested values are all rational).
-/
namespace MadelungS4

/-- The ladder index s = n_r + (2l+1)/(2 mu). -/
def sIdx (mu : Rat) (nr l : Nat) : Rat := nr + (2 * l + 1) / (2 * mu)

/-- The principal label N = n_r + 1 + l/mu. -/
def Nmu (mu : Rat) (nr l : Nat) : Rat := nr + 1 + l / mu

/-- Z = (2 mu^2 / R) s (s+1). -/
def Zmu (mu R s : Rat) : Rat := 2 * mu ^ 2 / R * (s * (s + 1))

/-- The index identity: N + 1/(2 mu) - 1 = s. -/
theorem index_identity (mu : Rat) (h : mu ≠ 0) (nr l : Nat) :
    Nmu mu nr l + 1 / (2 * mu) - 1 = sIdx mu nr l := by
  unfold Nmu sIdx; grind

/-- At mu = 1/2 the index is the integer N = n_r + 2l + 1. -/
theorem sIdx_half (nr l : Nat) : sIdx (1 / 2) nr l = nr + 2 * l + 1 := by
  unfold sIdx; grind

/-- At mu = 1/2 the label N of the deformed problem is n_r + 1 + 2l (n + l with n = n_r + l + 1). -/
theorem Nmu_half (nr l : Nat) : Nmu (1 / 2) nr l = nr + 2 * l + 1 := by
  unfold Nmu; grind

/-- Reduction to Theorem A: at mu = 1/2, Z_N = N(N+1)/(2R). -/
theorem Zmu_half (R : Rat) (hR : R ≠ 0) (nr l : Nat) :
    Zmu (1 / 2) R (sIdx (1 / 2) nr l) =
      (nr + 2 * l + 1) * (nr + 2 * l + 1 + 1) / (2 * R) := by
  rw [sIdx_half]; unfold Zmu; grind

/-- Algebra of the ladder: s(s+1) = n(n+2 alpha) + kappa(kappa+1), alpha = kappa + 1/2, s = kappa + n. -/
theorem ladder_algebra (kappa n : Rat) :
    (kappa + n) * (kappa + n + 1) = n * (n + 2 * (kappa + 1 / 2)) + kappa * (kappa + 1) := by
  grind

/-- Gegenbauer coefficient sequence for C_n^{(alpha)}-type solutions: seeds a0, a1 and the
two-step recursion c_{j+2} = (j-n)(j+n+2 alpha) / ((j+2)(j+1)) c_j. -/
def gseq (n : Nat) (alpha a0 a1 : Rat) : Nat → Rat
  | 0 => a0
  | 1 => a1
  | j + 2 => ((j : Rat) - n) * (j + n + 2 * alpha) / ((j + 2) * (j + 1)) * gseq n alpha a0 a1 j

/-- The coefficient form of the Gegenbauer ODE: (j+2)(j+1) c_{j+2} = (j-n)(j+n+2 alpha) c_j. -/
theorem gseq_ode (n : Nat) (alpha a0 a1 : Rat) (j : Nat) :
    ((j : Rat) + 2) * (j + 1) * gseq n alpha a0 a1 (j + 2) =
      ((j : Rat) - n) * (j + n + 2 * alpha) * gseq n alpha a0 a1 j := by
  have h1 : ((j : Rat) + 2) * (j + 1) ≠ 0 := by
    have h0 : (0 : Rat) ≤ j := by exact_mod_cast Nat.zero_le j
    have a : (0 : Rat) < j + 2 := by grind
    have b : (0 : Rat) < j + 1 := by grind
    have := Rat.mul_pos a b
    grind
  show ((j : Rat) + 2) * (j + 1) * (((j : Rat) - n) * (j + n + 2 * alpha) / ((j + 2) * (j + 1)) *
      gseq n alpha a0 a1 j) = _
  grind

/-- The polynomial terminates: c_{n+2} = 0 (the factor j - n vanishes at j = n). -/
theorem gseq_terminates (n : Nat) (alpha a0 a1 : Rat) : gseq n alpha a0 a1 (n + 2) = 0 := by
  show (((n : Rat) - n) * (n + n + 2 * alpha) / ((n + 2) * (n + 1))) * gseq n alpha a0 a1 n = 0
  have : ((n : Rat) - n) = 0 := by grind
  rw [this]; grind

/-- All later coefficients of the same parity vanish too: c_{n+2+2k} = 0. -/
theorem gseq_vanish (n : Nat) (alpha a0 a1 : Rat) (k : Nat) :
    gseq n alpha a0 a1 (n + 2 + 2 * k) = 0 := by
  induction k with
  | zero => simpa using gseq_terminates n alpha a0 a1
  | succ k ih =>
    have e : n + 2 + 2 * (k + 1) = (n + 2 + 2 * k) + 2 := by omega
    rw [e]
    show _ * gseq n alpha a0 a1 (n + 2 + 2 * k) = 0
    rw [ih]; grind

/-- With a1 = 0 all odd coefficients vanish (even polynomial). -/
theorem gseq_odd_zero (n : Nat) (alpha a0 : Rat) (k : Nat) :
    gseq n alpha a0 0 (2 * k + 1) = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have e : 2 * (k + 1) + 1 = (2 * k + 1) + 2 := by omega
    rw [e]
    show _ * gseq n alpha a0 0 (2 * k + 1) = 0
    rw [ih]; grind

/-- With a0 = 0 all even coefficients vanish (odd polynomial). -/
theorem gseq_even_zero (n : Nat) (alpha a1 : Rat) (k : Nat) :
    gseq n alpha 0 a1 (2 * k) = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have e : 2 * (k + 1) = (2 * k) + 2 := by omega
    rw [e]
    show _ * gseq n alpha 0 a1 (2 * k) = 0
    rw [ih]; grind

/-- Partial sums of the series sum_j c_j x^j (the polynomial is the sum up to n+1 terms). -/
def gpoly (n : Nat) (alpha a0 a1 : Rat) (x : Rat) : Nat → Rat
  | 0 => 0
  | M + 1 => gpoly n alpha a0 a1 x M + gseq n alpha a0 a1 M * x ^ M

theorem neg_pow_rat (x : Rat) (j : Nat) : (-x) ^ j = (-1) ^ j * x ^ j := by
  induction j with
  | zero => simp
  | succ j ih => rw [Rat.pow_succ, Rat.pow_succ, Rat.pow_succ, ih]; grind

theorem neg_one_pow_even (k : Nat) : (-1 : Rat) ^ (2 * k) = 1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : 2 * (k + 1) = 2 * k + 1 + 1 := by omega
    rw [e, Rat.pow_succ, Rat.pow_succ, ih]; grind

theorem neg_one_pow_odd (k : Nat) : (-1 : Rat) ^ (2 * k + 1) = -1 := by
  rw [Rat.pow_succ, neg_one_pow_even]; grind

/-- Parity of the even solution (a1 = 0, n even): P(-x) = P(x), term by term. -/
theorem gpoly_even_parity (n : Nat) (alpha a0 x : Rat) (M : Nat) :
    gpoly n alpha a0 0 (-x) M = gpoly n alpha a0 0 x M := by
  induction M with
  | zero => rfl
  | succ M ih =>
    show gpoly n alpha a0 0 (-x) M + gseq n alpha a0 0 M * (-x) ^ M =
      gpoly n alpha a0 0 x M + gseq n alpha a0 0 M * x ^ M
    rw [ih, neg_pow_rat]
    obtain ⟨k, hk⟩ : ∃ k, M = 2 * k ∨ M = 2 * k + 1 := ⟨M / 2, by omega⟩
    rcases hk with hk | hk
    · subst hk; rw [neg_one_pow_even]; grind
    · subst hk; rw [gseq_odd_zero]; grind

/-- Parity of the odd solution (a0 = 0, n odd): P(-x) = -P(x). -/
theorem gpoly_odd_parity (n : Nat) (alpha a1 x : Rat) (M : Nat) :
    gpoly n alpha 0 a1 (-x) M = -gpoly n alpha 0 a1 x M := by
  induction M with
  | zero => rfl
  | succ M ih =>
    show gpoly n alpha 0 a1 (-x) M + gseq n alpha 0 a1 M * (-x) ^ M =
      -(gpoly n alpha 0 a1 x M + gseq n alpha 0 a1 M * x ^ M)
    rw [ih, neg_pow_rat]
    obtain ⟨k, hk⟩ : ∃ k, M = 2 * k ∨ M = 2 * k + 1 := ⟨M / 2, by omega⟩
    rcases hk with hk | hk
    · subst hk; rw [gseq_even_zero]; grind
    · subst hk; rw [neg_one_pow_odd]; grind

/-- Self-adjointness threshold at the level of the exponent kappa_l = (2l+1)/(2 mu):
kappa_l >= 1 (limit-point at the end) iff 2 mu <= 2l+1.  (mu > 0.) -/
theorem kappa_ge_one_iff (mu : Rat) (hmu : 0 < mu) (l : Nat) :
    1 ≤ ((2 * l + 1) / (2 * mu) : Rat) ↔ 2 * mu ≤ 2 * l + 1 := by
  have hp : (0 : Rat) < 2 * mu := by grind
  have hk : ((2 * l + 1) / (2 * mu) : Rat) * (2 * mu) = 2 * l + 1 := by grind
  constructor
  · intro h
    have := Rat.mul_le_mul_of_nonneg_right h (Rat.le_of_lt hp)
    grind
  · intro h
    by_cases h1 : 1 ≤ ((2 * l + 1) / (2 * mu) : Rat)
    · exact h1
    · have := Rat.mul_lt_mul_of_pos_right (Rat.not_le.mp h1) hp
      grind

/-- Every angular channel is limit-point iff mu <= 1/2 (the l = 0 channel is the binding one). -/
theorem all_limit_point_iff (mu : Rat) (hmu : 0 < mu) :
    (∀ l : Nat, 1 ≤ ((2 * l + 1) / (2 * mu) : Rat)) ↔ mu ≤ 1 / 2 := by
  constructor
  · intro h
    have := (kappa_ge_one_iff mu hmu 0).mp (h 0)
    grind
  · intro h l
    rw [kappa_ge_one_iff mu hmu l]
    have : (0 : Rat) ≤ l := by exact_mod_cast Nat.zero_le l
    grind

end MadelungS4
