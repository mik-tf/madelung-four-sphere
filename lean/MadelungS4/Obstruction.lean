/-!
# Module 5: the smoothness obstruction (Theorem B, geometric part)

The deformed lift has metric `g = R (d theta^2 + rho^2 sin^2 theta g_{S^{n-1}})`, rho = 2 mu (n = 4)
or rho = mu (n = 3).  For the warped product with f = rho sin theta,
`Scal = -2(n-1) f''/f + (n-1)(n-2)(1-f'^2)/f^2`.  We check the algebra: Scal is bounded on
(0, pi) iff rho^2 = 1.  The textbook facts (smooth => bounded curvature; rho = 1 => smooth round
sphere) are explicit hypotheses of the final theorems, never axioms.
-/
namespace MadelungS4

theorem sq_nn (a : Rat) : 0 ≤ a * a := by
  rcases Rat.le_total (a := 0) (b := a) with h | h
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (a := -a) (b := -a) (by grind) (by grind)
    grind

/-- Scalar curvature of the (unit-radius) warped product d theta^2 + rho^2 sin^2 theta g_S in
dimension n, written in terms of s2 = sin^2 theta, using f''/f = -1 and f'^2 = rho^2 (1 - s2). -/
def scalRaw (n rho2 s2 : Rat) : Rat :=
  2 * (n - 1) + (n - 1) * (n - 2) * (1 - rho2 * (1 - s2)) / (rho2 * s2)

/-- The simplified form: n(n-1) + (n-1)(n-2)(1 - rho^2)/(rho^2 sin^2 theta). -/
def scalSimp (n rho2 s2 : Rat) : Rat :=
  n * (n - 1) + (n - 1) * (n - 2) * (1 - rho2) / (rho2 * s2)

theorem scal_simplify (n rho2 s2 : Rat) (h1 : rho2 ≠ 0) (h2 : s2 ≠ 0) :
    scalRaw n rho2 s2 = scalSimp n rho2 s2 := by
  unfold scalRaw scalSimp
  have h : rho2 * s2 ≠ 0 := by
    intro h; rcases Rat.mul_eq_zero.mp h with h | h <;> contradiction
  grind

/-- Scal is bounded on 0 < sin^2 <= 1. -/
def ScalBounded (n rho2 : Rat) : Prop :=
  ∃ B : Rat, ∀ s2 : Rat, 0 < s2 → s2 ≤ 1 → scalSimp n rho2 s2 ≤ B ∧ -B ≤ scalSimp n rho2 s2

/-- If rho^2 = 1 the curvature is the constant n(n-1) (round sphere). -/
theorem scal_round (n s2 : Rat) : scalSimp n 1 s2 = n * (n - 1) := by
  unfold scalSimp; grind

theorem lt_sq (x K : Rat) : x < x * x + K * K + 2 := by
  have h1 := sq_nn (x - 1/2)
  have h2 := sq_nn K
  grind

theorem core_pos (c K B : Rat) (hK : 0 < K)
    (hB : ∀ s2 : Rat, 0 < s2 → s2 ≤ 1 → c + K / s2 ≤ B) : False := by
  have ht : 0 < (B - c) * (B - c) + K * K + 2 := by
    have h1 := sq_nn (B - c); have h2 := sq_nn K; grind
  have hlt := lt_sq (B - c) K
  have hKt : K < (B - c) * (B - c) + K * K + 2 := by
    have h1 := sq_nn (K - 1/2); have h2 := sq_nn (B - c); grind
  generalize (B - c) * (B - c) + K * K + 2 = t at ht hlt hKt
  have hs : 0 < K / t := by
    have : K / t = K * t⁻¹ := Rat.div_def K t
    have : 0 < t⁻¹ := Rat.inv_pos.mpr ht
    have := Rat.mul_pos hK this
    grind
  have hmul : K / t * t = K := by grind
  have hs1 : K / t ≤ 1 := by
    by_cases hh : K / t ≤ 1
    · exact hh
    · have := Rat.mul_lt_mul_of_pos_right (Rat.not_le.mp hh) ht
      grind
  have e : K / (K / t) = t := by grind
  have := hB (K / t) hs hs1
  grind

/-- Core of the obstruction: `c + K / s` bounded above and below on (0,1] forces K = 0. -/
theorem core_zero (c K B : Rat)
    (hB : ∀ s2 : Rat, 0 < s2 → s2 ≤ 1 → c + K / s2 ≤ B ∧ -B ≤ c + K / s2) : K = 0 := by
  by_cases hk : K = 0
  · exact hk
  · exfalso
    by_cases hp : 0 < K
    · exact core_pos c K B hp (fun s h1 h2 => (hB s h1 h2).1)
    · have hn : 0 < -K := by grind
      refine core_pos (-c) (-K) B hn (fun s h1 h2 => ?_)
      have := (hB s h1 h2).2
      have e : -K / s = -(K / s) := by grind
      grind

theorem div_assoc_rat (A r s : Rat) (hr : r ≠ 0) (hs : s ≠ 0) : A / (r * s) = A / r / s := by
  grind

/-- Dimension n >= 3, rho^2 > 0: Scal is bounded iff rho^2 = 1. -/
theorem scal_bounded_iff (n rho2 : Rat) (hn : 3 ≤ n) (hr : 0 < rho2) :
    ScalBounded n rho2 ↔ rho2 = 1 := by
  constructor
  · rintro ⟨B, hB⟩
    have hrne : rho2 ≠ 0 := by grind
    have hK : ∀ s2 : Rat, 0 < s2 →
        scalSimp n rho2 s2 = n * (n - 1) + ((n - 1) * (n - 2) * (1 - rho2) / rho2) / s2 := by
      intro s2 hs
      have hsne : s2 ≠ 0 := by grind
      unfold scalSimp
      rw [div_assoc_rat _ _ _ hrne hsne]
    have h0 := core_zero (n * (n - 1)) ((n - 1) * (n - 2) * (1 - rho2) / rho2) B
      (fun s h1 h2 => by rw [← hK s h1]; exact hB s h1 h2)
    have h2 : (n - 1) * (n - 2) * (1 - rho2) = 0 := by
      have e : (n - 1) * (n - 2) * (1 - rho2) / rho2 * rho2 = (n - 1) * (n - 2) * (1 - rho2) := by
        grind
      rw [← e, h0]; grind
    have hn1 : 0 < n - 1 := by grind
    have hn2 : 0 < n - 2 := by grind
    have hc : 0 < (n - 1) * (n - 2) := Rat.mul_pos hn1 hn2
    rcases Rat.mul_eq_zero.mp h2 with h | h
    · grind
    · grind
  · intro h
    subst h
    refine ⟨n * (n - 1) * n * (n - 1) + 1, fun s2 _ _ => ?_⟩
    rw [scal_round]
    have : 0 ≤ (n * (n - 1) - 1) * (n * (n - 1) - 1) := sq_nn _
    have : 0 ≤ (n * (n - 1) + 1) * (n * (n - 1) + 1) := sq_nn _
    grind

/-- Smoothness criterion for the spindle S^4_mu (n = 4, rho = 2 mu): the named hypotheses are
`smooth -> bounded curvature` and `rho = 1 -> smooth round sphere`. -/
theorem spindle_smooth_iff (mu : Rat) (hmu : 0 < mu) (Smooth : Prop)
    (h_bdd : Smooth → ScalBounded 4 (4 * mu ^ 2))
    (h_round : 4 * mu ^ 2 = 1 → Smooth) :
    Smooth ↔ mu = 1 / 2 := by
  have hr : 0 < 4 * mu ^ 2 := by
    have : 0 < mu * mu := Rat.mul_pos hmu hmu
    grind
  have key : 4 * mu ^ 2 = 1 ↔ mu = 1 / 2 := by
    constructor
    · intro h
      have : (2 * mu - 1) * (2 * mu + 1) = 0 := by grind
      rcases Rat.mul_eq_zero.mp this with h | h <;> grind
    · intro h; subst h; grind
  constructor
  · intro hs
    exact key.mp ((scal_bounded_iff 4 _ (by grind) hr).mp (h_bdd hs))
  · intro h; exact h_round (key.mpr h)

/-- Smoothness criterion for the 3D cone (n = 3, rho = mu): smooth iff mu = 1. -/
theorem cone_smooth_iff (mu : Rat) (hmu : 0 < mu) (Smooth : Prop)
    (h_bdd : Smooth → ScalBounded 3 (mu ^ 2))
    (h_round : mu ^ 2 = 1 → Smooth) :
    Smooth ↔ mu = 1 := by
  have hr : 0 < mu ^ 2 := by
    have : 0 < mu * mu := Rat.mul_pos hmu hmu
    grind
  have key : mu ^ 2 = 1 ↔ mu = 1 := by
    constructor
    · intro h
      have : (mu - 1) * (mu + 1) = 0 := by grind
      rcases Rat.mul_eq_zero.mp this with h | h <;> grind
    · intro h; subst h; grind
  constructor
  · intro hs
    exact key.mp ((scal_bounded_iff 3 _ (by grind) hr).mp (h_bdd hs))
  · intro h; exact h_round (key.mpr h)

/-- The Coulomb exponent: the weight behaves like r^(2 mu - 2); it is the Coulomb exponent -1
iff mu = 1/2. -/
theorem coulomb_exponent_iff (mu : Rat) : 2 * mu - 2 = -1 ↔ mu = 1 / 2 := by grind

/-- Weight identity: 4 r * (R / (2 r^2 c2)) = (4 mu^2 R / (c2 r)) / (2 mu^2)  (c2 = cosh^-2 factor). -/
theorem weight_identity (r R c2 mu : Rat) (hr : r ≠ 0) (hc : c2 ≠ 0) (hm : mu ≠ 0) :
    4 * r * (R / (2 * r ^ 2 * c2)) = (4 * mu ^ 2 * R * c2 / r) / (2 * mu ^ 2) * (1 / c2 ^ 2) := by
  grind

/-- sech^2 = 1 - tanh^2 and the spindle coefficient: with s = sin theta = tanh(mu chi),
the conformal factor 4 mu^2 R sech^2 equals R (2 mu)^2 sin^2 theta' where sin theta' = sech. -/
theorem spindle_coefficient (R mu sech2 tanh2 : Rat) (h : sech2 = 1 - tanh2) :
    4 * mu ^ 2 * R * sech2 = R * (2 * mu) ^ 2 * (1 - tanh2) := by grind

end MadelungS4
