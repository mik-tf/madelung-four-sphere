/-!
# Module 2: Tietz weight, conformal factor, stereographic coordinates, Kelvin inversion

Over `Rat`: R > 0 is the Tietz radius, r = |u|^2 = |x| > 0, s = r.
-/
namespace MadelungS4

/-- Tietz weight w(x) = 2 / (r (1 + r/R)^2). -/
def tietz (R r : Rat) : Rat := 2 / (r * (1 + r / R) ^ 2)

/-- Conformal factor of the stereographic chart onto S^4_a, a^2 = R: Omega = 2 / (1 + r/R). -/
def omega (R r : Rat) : Rat := 2 / (1 + r / R)

/-- W = 4 r w = 2 Omega^2, hence the zero-energy equation -Lap psi = Z w psi lifts to
    L phi = 2 Z phi (the lift constant lambda = 2 Z). -/
theorem lift_weight (R r : Rat) (hR : R ≠ 0) (hr : r ≠ 0) (h1 : R + r ≠ 0) :
    4 * r * tietz R r = 2 * omega R r ^ 2 := by
  unfold tietz omega
  have h2 : 1 + r / R ≠ 0 := by
    intro h; apply h1; have : R + r = R * (1 + r / R) := by grind
    rw [this, h]; grind
  grind

/-- Eigenvalue of the conformal Laplacian L = -Lap + Scal/6 on S^4_a (a^2 = R), degree k:
    (k(k+3) + 2)/R. -/
def eigL (R : Rat) (k : Nat) : Rat := ((k : Rat) * (k + 3) + 12 / 6) / R

theorem eigL_factor (R : Rat) (k : Nat) :
    eigL R k = ((k : Rat) + 1) * ((k : Rat) + 2) / R := by
  unfold eigL; grind

/-- lambda = 2 Z with N = k + 1 gives Z_N = N (N+1) / (2 R). -/
def Zsp (R : Rat) (N : Nat) : Rat := (N : Rat) * ((N : Rat) + 1) / (2 * R)

theorem Z_from_eigL (R : Rat) (hR : R ≠ 0) (k : Nat) :
    2 * Zsp R (k + 1) = eigL R k := by
  unfold Zsp eigL; push_cast; grind

/-- Stereographic chart: |xi|^2 = R, i.e. xi lands on the sphere of radius a, a^2 = R.
    Components: |2 R u / (R + s)|^2 = 4 R^2 s / (R+s)^2 and height^2 = R (s - R)^2 / (R+s)^2. -/
theorem stereo_on_sphere (R s : Rat) (h : R + s ≠ 0) :
    4 * R ^ 2 * s / (R + s) ^ 2 + R * (s - R) ^ 2 / (R + s) ^ 2 = R := by
  grind

/-- Conformality of the chart: |d xi (v)|^2 = Omega^2 |v|^2.  With s = |u|^2, p = <u,v>, q = |v|^2,
    t = R + s: the tangent norm is
      4R^2 q/t^2 - 16 R^2 p^2/t^3 + 16 R^2 s p^2/t^4 + 16 R^3 p^2/t^4 = 4 R^2 q / t^2. -/
theorem stereo_conformal (R s p q : Rat) (h : R + s ≠ 0) :
    4 * R ^ 2 * q / (R + s) ^ 2 - 16 * R ^ 2 * p ^ 2 / (R + s) ^ 3
      + 16 * R ^ 2 * s * p ^ 2 / (R + s) ^ 4 + 16 * R ^ 3 * p ^ 2 / (R + s) ^ 4
      = (2 * R / (R + s)) ^ 2 * q := by
  grind

/-- The conformal factor in the chart is 2R/(R+s) = 2/(1+s/R). -/
theorem omega_chart (R s : Rat) (hR : R ≠ 0) (h : R + s ≠ 0) :
    2 * R / (R + s) = omega R s := by
  unfold omega
  have h2 : 1 + s / R ≠ 0 := by
    intro h'; apply h; have : R + s = R * (1 + s / R) := by grind
    rw [this, h']; grind
  grind

/-- Kelvin inversion u -> R u / |u|^2 sends s -> R^2/s.  Equator-preserving pole swap:
    the horizontal part 2 R /(R + s) is unchanged, the height (s - R)/(R + s) changes sign. -/
theorem kelvin_horizontal (R s : Rat) (hR : R ≠ 0) (hs : s ≠ 0) (h : R + s ≠ 0) :
    2 * R * (R / s) / (R + R ^ 2 / s) = 2 * R / (R + s) := by
  have h2 : R + R ^ 2 / s ≠ 0 := by
    intro h'; apply h; have : R + s = s / R * (R + R ^ 2 / s) := by grind
    rw [this, h']; grind
  grind

theorem kelvin_height (R s : Rat) (hR : R ≠ 0) (hs : s ≠ 0) (h : R + s ≠ 0) :
    (R ^ 2 / s - R) / (R + R ^ 2 / s) = -((s - R) / (R + s)) := by
  have h2 : R + R ^ 2 / s ≠ 0 := by
    intro h'; apply h; have : R + s = s / R * (R + R ^ 2 / s) := by grind
    rw [this, h']; grind
  grind

end MadelungS4
