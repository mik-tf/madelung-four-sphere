import MadelungS4.Spectrum
/-!
# Module 6: Kelvin inversion symmetry at mu = 1/2

The radial profile of the (n, l) state is `f_l(x) = x^l / (1+x)^(2l+1)` (x = r/R) times a
Gegenbauer polynomial of degree n_r in the variable (x-1)/(x+1).  The inversion x -> 1/x maps
`f_l` to `x f_l` (the factor x is the Jacobian weight), and sends the Gegenbauer variable
t -> -t, so the polynomial contributes its parity (-1)^(n_r).  With N = n_r + 1 + 2l the total
sign is (-1)^(N-1).
-/
namespace MadelungS4

theorem pw_inv (x : Rat) (hx : x ≠ 0) (l : Nat) : (1 / x) ^ l * x ^ l = 1 := by
  induction l with
  | zero => simp
  | succ l ih =>
    rw [Rat.pow_succ, Rat.pow_succ]
    have : (1 / x) ^ l * (1 / x) * (x ^ l * x) = ((1 / x) ^ l * x ^ l) * ((1 / x) * x) := by grind
    rw [this, ih]; grind

theorem pw_one_add (x : Rat) (hx : x ≠ 0) (k : Nat) : (1 + 1 / x) ^ k * x ^ k = (1 + x) ^ k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Rat.pow_succ, Rat.pow_succ, Rat.pow_succ]
    have : (1 + 1 / x) ^ k * (1 + 1 / x) * (x ^ k * x) =
        ((1 + 1 / x) ^ k * x ^ k) * ((1 + 1 / x) * x) := by grind
    rw [this, ih]; grind

theorem pw_double (x : Rat) (l : Nat) : x ^ (2 * l + 1) = x ^ l * x ^ l * x := by
  induction l with
  | zero => simp
  | succ l ih =>
    have e : 2 * (l + 1) + 1 = (2 * l + 1) + 1 + 1 := by omega
    rw [e, Rat.pow_succ, Rat.pow_succ, ih, Rat.pow_succ]; grind

/-- Radial profile of the mu = 1/2 state. -/
def prof (l : Nat) (x : Rat) : Rat := x ^ l / (1 + x) ^ (2 * l + 1)

/-- Kelvin inversion: `f_l(1/x) = x f_l(x)` for x > 0. -/
theorem kelvin_profile (x : Rat) (hx : 0 < x) (l : Nat) :
    prof l (1 / x) = x * prof l x := by
  have hx0 : x ≠ 0 := by grind
  have h1 := pw_inv x hx0 l
  have h2 := pw_one_add x hx0 (2 * l + 1)
  have h3 := pw_double x l
  have hb : (1 + x) ^ (2 * l + 1) ≠ 0 := by
    have : 0 < (1 + x) ^ (2 * l + 1) := by
      generalize 2 * l + 1 = k
      induction k with
      | zero => simp; grind
      | succ k ih => rw [Rat.pow_succ]; exact Rat.mul_pos ih (by grind)
    grind
  have hv : (1 + 1 / x) ^ (2 * l + 1) ≠ 0 := by
    intro h; rw [h] at h2; grind
  unfold prof
  have hxl : x ^ l ≠ 0 := by
    intro h; rw [h] at h1; grind
  have hu : (1 / x) ^ l ≠ 0 := by
    intro h; rw [h] at h1; grind
  grind

/-- Sign of Kelvin inversion on level N. -/
def kelvinSign (N : Nat) : Rat := (-1) ^ (N - 1)

/-- With N = n_r + 1 + 2 l the Kelvin sign is (-1)^(n_r), the Gegenbauer parity. -/
theorem neg_pow_add_even (nr l : Nat) : (-1 : Rat) ^ (nr + 2 * l) = (-1) ^ nr := by
  induction l with
  | zero => simp
  | succ l ih =>
    have e2 : nr + 2 * (l + 1) = (nr + 2 * l) + 1 + 1 := by omega
    rw [e2, Rat.pow_succ, Rat.pow_succ, ih]; grind

theorem kelvinSign_eq (nr l : Nat) : kelvinSign (nr + 1 + 2 * l) = (-1) ^ nr := by
  unfold kelvinSign
  have e : nr + 1 + 2 * l - 1 = nr + 2 * l := by omega
  rw [e]
  exact neg_pow_add_even nr l

/-- Gegenbauer parity branches: the even-seeded polynomial (a1 = 0) is even and the odd-seeded
one (a0 = 0) is odd, so Kelvin inversion (t -> -t) multiplies the degree n_r polynomial by
(-1)^(n_r). -/
theorem kelvin_gegenbauer_parity (n : Nat) (alpha a x : Rat) (M : Nat) :
    gpoly n alpha a 0 (-x) M = gpoly n alpha a 0 x M ∧
    gpoly n alpha 0 a (-x) M = - gpoly n alpha 0 a x M :=
  ⟨gpoly_even_parity n alpha a x M, gpoly_odd_parity n alpha a x M⟩

end MadelungS4
