/-!
# Module 1: the Kustaanheimo-Stiefel (Hopf) map, exact polynomial identities

u = (z1, z2) with z1 = a + i b, z2 = c + i d, and
x1 + i x2 = 2 z1 conj(z2), x3 = |z1|^2 - |z2|^2.
Everything is over `Int`, so the identities hold for all integer points, and since they
are polynomial identities they hold identically (checked by the `grind` ring normaliser).
-/
namespace MadelungS4

def hx1 (a b c d : Int) : Int := 2 * (a * c + b * d)
def hx2 (a b c d : Int) : Int := 2 * (b * c - a * d)
def hx3 (a b c d : Int) : Int := a ^ 2 + b ^ 2 - c ^ 2 - d ^ 2

/-- |x| = |u|^2 in squared form: |x|^2 = (|u|^2)^2. -/
theorem hopf_norm (a b c d : Int) :
    hx1 a b c d ^ 2 + hx2 a b c d ^ 2 + hx3 a b c d ^ 2 = (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) ^ 2 := by
  unfold hx1 hx2 hx3; grind

/-- Circle action u -> e^{i zeta} u, with (p, q) = (cos zeta, sin zeta), p^2 + q^2 = 1. -/
def rotRe (p q a b : Int) : Int := p * a - q * b
def rotIm (p q a b : Int) : Int := q * a + p * b

theorem hopf_x1_invariant (p q a b c d : Int) (h : p ^ 2 + q ^ 2 = 1) :
    hx1 (rotRe p q a b) (rotIm p q a b) (rotRe p q c d) (rotIm p q c d) = hx1 a b c d := by
  unfold hx1 rotRe rotIm; grind

theorem hopf_x2_invariant (p q a b c d : Int) (h : p ^ 2 + q ^ 2 = 1) :
    hx2 (rotRe p q a b) (rotIm p q a b) (rotRe p q c d) (rotIm p q c d) = hx2 a b c d := by
  unfold hx2 rotRe rotIm; grind

theorem hopf_x3_invariant (p q a b c d : Int) (h : p ^ 2 + q ^ 2 = 1) :
    hx3 (rotRe p q a b) (rotIm p q a b) (rotRe p q c d) (rotIm p q c d) = hx3 a b c d := by
  unfold hx3 rotRe rotIm; grind

/-- Conversely the fibre direction: the orbit tangent i u = (-b, a, -d, c) is killed by d pi. -/
def D1 (a b c d a' b' c' d' : Int) : Int := 2 * (a' * c + a * c' + b' * d + b * d')
def D2 (a b c d a' b' c' d' : Int) : Int := 2 * (b' * c + b * c' - a' * d - a * d')
def D3 (a b c d a' b' c' d' : Int) : Int := 2 * (a * a' + b * b' - c * c' - d * d')

theorem dpi_kills_orbit (a b c d : Int) :
    D1 a b c d (-b) a (-d) c = 0 ∧ D2 a b c d (-b) a (-d) c = 0 ∧ D3 a b c d (-b) a (-d) c = 0 := by
  unfold D1 D2 D3; grind

/-- Submersion identity: |d pi_u v|^2 = 4 (|u|^2 |v|^2 - <i u, v>^2). -/
theorem dpi_norm (a b c d a' b' c' d' : Int) :
    D1 a b c d a' b' c' d' ^ 2 + D2 a b c d a' b' c' d' ^ 2 + D3 a b c d a' b' c' d' ^ 2 =
      4 * ((a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) * (a' ^ 2 + b' ^ 2 + c' ^ 2 + d' ^ 2)
        - (-b * a' + a * b' - d * c' + c * d') ^ 2) := by
  unfold D1 D2 D3; grind

end MadelungS4
