/-!
# Module 3: multiplicities of the zero-energy levels (Theorem A)

Labels (n, l, m) with n + l = N, n >= l + 1, |m| <= l.  The multiplicity of level N is
floor((N+1)/2)^2 = 1,1,4,4,9,9,...  Also the harmonic-polynomial dimension count in R^5,
and the T-invariant count.
-/
namespace MadelungS4

/-- Sum of the first m odd numbers. -/
def oddSum (m : Nat) : Nat := ((List.range m).map (fun l => 2 * l + 1)).sum

theorem oddSum_eq (m : Nat) : oddSum m = m ^ 2 := by
  induction m with
  | zero => simp [oddSum]
  | succ k ih =>
    unfold oddSum at *
    rw [List.range_succ, List.map_append, List.sum_append]
    simp [ih]; grind

/-- The labels of level N with a given l: n = N - l, m in [-l, l]; empty unless n >= l + 1. -/
def branch (N l : Nat) : List (Nat × Nat × Int) :=
  if l + 1 + l ≤ N then (List.range (2 * l + 1)).map (fun (i : Nat) => (N - l, l, (i : Int) - l)) else []

/-- Explicit enumeration of all labels (n, l, m) of level N. -/
def labels (N : Nat) : List (Nat × Nat × Int) :=
  (List.range (N + 1)).flatMap (branch N)

theorem branch_length (N l : Nat) :
    (branch N l).length = if l + 1 + l ≤ N then 2 * l + 1 else 0 := by
  unfold branch; split <;> simp

theorem mem_branch (N l n : Nat) (m : Int) :
    (n, l, m) ∈ branch N l ↔ n + l = N ∧ l + 1 ≤ n ∧ -(l : Int) ≤ m ∧ m ≤ l := by
  unfold branch
  by_cases hc : l + 1 + l ≤ N
  · rw [if_pos hc, List.mem_map]
    constructor
    · rintro ⟨i, hi, he⟩
      simp only [List.mem_range, Prod.mk.injEq] at hi he
      omega
    · rintro ⟨h1, h2, h3, h4⟩
      refine ⟨(m + l).toNat, ?_, ?_⟩
      · simp only [List.mem_range]; omega
      · simp only [Prod.mk.injEq]
        refine ⟨by omega, trivial, by omega⟩
  · rw [if_neg hc]
    simp only [List.not_mem_nil, false_iff]
    omega

theorem mem_labels (N n l : Nat) (m : Int) :
    (n, l, m) ∈ labels N ↔ n + l = N ∧ l + 1 ≤ n ∧ -(l : Int) ≤ m ∧ m ≤ l := by
  unfold labels
  rw [List.mem_flatMap]
  constructor
  · rintro ⟨l', hl', hc⟩
    have hm : l' = l := by
      unfold branch at hc
      split at hc
      · rcases List.mem_map.mp hc with ⟨i, _, he⟩
        simp only [Prod.mk.injEq] at he
        omega
      · simp at hc
    subst hm
    exact (mem_branch N l' n m).mp hc
  · intro h
    refine ⟨l, ?_, (mem_branch N l n m).mpr h⟩
    simp only [List.mem_range]; omega

/-- The l-component of any element of `branch N l` is l. -/
theorem branch_snd (N l : Nat) (x : Nat × Nat × Int) (hx : x ∈ branch N l) : x.2.1 = l := by
  unfold branch at hx
  split at hx
  · rcases List.mem_map.mp hx with ⟨i, _, he⟩
    rw [← he]
  · simp at hx

theorem labels_length_aux (N : Nat) : ∀ M : Nat, M ≤ N + 1 →
    ((List.range M).map (fun l => (branch N l).length)).sum = oddSum (min M ((N + 1) / 2)) := by
  intro M
  induction M with
  | zero => intro _; simp [oddSum]
  | succ k ih =>
    intro hk
    rw [List.range_succ, List.map_append, List.sum_append, ih (by omega)]
    simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, Nat.add_zero, branch_length]
    by_cases hc : k + 1 + k ≤ N
    · rw [if_pos hc]
      have e1 : min (k + 1) ((N + 1) / 2) = k + 1 := by omega
      have e2 : min k ((N + 1) / 2) = k := by omega
      rw [e1, e2]
      unfold oddSum
      rw [List.range_succ, List.map_append, List.sum_append]
      simp
    · rw [if_neg hc]
      have e1 : min (k + 1) ((N + 1) / 2) = min k ((N + 1) / 2) := by omega
      rw [e1]; simp

theorem labels_length (N : Nat) : (labels N).length = ((N + 1) / 2) ^ 2 := by
  unfold labels
  rw [List.length_flatMap, labels_length_aux N (N + 1) (Nat.le_refl _),
    show min (N + 1) ((N + 1) / 2) = (N + 1) / 2 by omega, oddSum_eq]

theorem labels_nodup (N : Nat) : (labels N).Nodup := by
  unfold labels List.Nodup
  rw [List.pairwise_flatMap]
  constructor
  · intro l _
    unfold branch
    split
    · apply List.Pairwise.map (R := fun a b => a ≠ b)
      · intro i j h hij
        simp only [Prod.mk.injEq] at hij
        omega
      · exact List.nodup_range
    · exact List.Pairwise.nil
  · apply List.Pairwise.imp _ List.pairwise_lt_range
    intro a b hab x hx y hy hxy
    have h1 := branch_snd N a x hx
    have h2 := branch_snd N b y hy
    rw [hxy] at h1
    omega

/-- Closed form of the multiplicities: 1,1,4,4,9,9,16,16,25. -/
theorem mult_values :
    (List.range 9).map (fun k => ((k + 2) / 2) ^ 2) = [1, 1, 4, 4, 9, 9, 16, 16, 25] := by decide

/-- L^2 count minus the (N, 0) state. -/
theorem mult_minus_one :
    (List.range 6).map (fun k => ((k + 2) / 2) ^ 2 - 1) = [0, 0, 3, 3, 8, 8] := by decide

/-! ### Harmonic polynomials on R^5 and the T-invariant count -/

/-- Cumulative sum. -/
def cum (f : Nat → Nat) : Nat → Nat
  | 0 => f 0
  | k + 1 => cum f k + f (k + 1)

def one : Nat → Nat := fun _ => 1

/-- number of monomials of degree k in 1..5 variables, by the stars-and-bars recursion
    M_{v+1}(k) = sum_{j <= k} M_v(j). -/
def mon1 : Nat → Nat := one
def mon2 : Nat → Nat := cum mon1
def mon3 : Nat → Nat := cum mon2
def mon4 : Nat → Nat := cum mon3
def mon5 : Nat → Nat := cum mon4

theorem mon2_closed (k : Nat) : mon2 k = k + 1 := by
  induction k with
  | zero => simp [mon2, cum, mon1, one]
  | succ k ih => simp only [mon2, cum] at *; simp [mon1, one] at *; omega

theorem mon3_closed (k : Nat) : 2 * mon3 k = (k + 1) * (k + 2) := by
  induction k with
  | zero => simp [mon3, cum, mon2, mon1, one]
  | succ k ih =>
    have := mon2_closed (k + 1)
    simp only [mon3, cum] at *; rw [this]; grind

theorem mon4_closed (k : Nat) : 6 * mon4 k = (k + 1) * (k + 2) * (k + 3) := by
  induction k with
  | zero => simp [mon4, cum, mon3, mon2, mon1, one]
  | succ k ih =>
    have := mon3_closed (k + 1)
    simp only [mon4, cum] at *; grind

theorem mon5_closed (k : Nat) : 24 * mon5 k = (k + 1) * (k + 2) * (k + 3) * (k + 4) := by
  induction k with
  | zero => simp [mon5, cum, mon4, mon3, mon2, mon1, one]
  | succ k ih =>
    have := mon4_closed (k + 1)
    simp only [mon5, cum] at *; grind

/-- dim H_k(R^5) = (number of degree k monomials) - (number of degree k-2 monomials)
    = (k+1)(k+2)(2k+3)/6, written with the shift k + 2 to avoid truncated subtraction. -/
theorem harmonic_dim (k : Nat) :
    6 * (mon5 (k + 2) - mon5 k) = (k + 3) * (k + 4) * (2 * k + 7) := by
  have h1 := mon5_closed (k + 2)
  have h2 := mon5_closed k
  have : mon5 k ≤ mon5 (k + 2) := by
    show mon5 k ≤ mon5 (k + 2)
    simp only [mon5, cum]; omega
  grind

/-- dim H_k(R^5) = sum_{j <= k} (j+1)^2, the SO(4) decomposition H_k = sum_j V_{j/2} (x) V_{j/2}. -/
def sumSq (k : Nat) : Nat := ((List.range (k + 1)).map (fun j => (j + 1) ^ 2)).sum

theorem sumSq_closed (k : Nat) : 6 * sumSq k = (k + 1) * (k + 2) * (2 * k + 3) := by
  induction k with
  | zero => simp [sumSq]
  | succ k ih =>
    unfold sumSq at *
    rw [List.range_succ, List.map_append, List.sum_append]
    simp; grind

/-- T-invariant count in H_k: V_{j/2} has a weight-zero vector iff j is even (j = 2l), and
    then the other factor contributes 2l+1 = j+1.  Sum over even j <= k of (j+1). -/
def tInv (k : Nat) : Nat :=
  ((List.range (k + 1)).map (fun j => if j % 2 = 0 then j + 1 else 0)).sum

theorem tInv_closed (k : Nat) : tInv k = (k / 2 + 1) ^ 2 := by
  induction k with
  | zero => simp [tInv]
  | succ k ih =>
    unfold tInv at *
    rw [List.range_succ, List.map_append, List.sum_append, ih]
    simp
    by_cases h : (k + 1) % 2 = 0
    · rw [if_pos h]; grind
    · rw [if_neg h]; grind

/-- The T-invariant count in H_k equals the multiplicity of level N = k + 1. -/
theorem tInv_eq_mult (k : Nat) : tInv k = ((k + 1 + 1) / 2) ^ 2 := by
  rw [tInv_closed]; congr 1; omega

end MadelungS4
