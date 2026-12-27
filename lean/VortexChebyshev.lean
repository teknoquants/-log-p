-- Mathlib lemmas for Appendix A.2 (not compiled in the authors' environment).
import Mathlib

namespace VortexChebyshev

/-- The 2-periodic sawtooth g(t) = ⌊(t+1)/2⌋ − t/2. -/
noncomputable def saw (t : ℝ) : ℝ := (⌊(t + 1) / 2⌋ : ℝ) - t / 2

/-- Lemma 3.1 in real form: ⌊(t+1)/2⌋ = t/2 + g(t). -/
theorem count_eq_half_add_saw (t : ℝ) : (⌊(t + 1) / 2⌋ : ℝ) = t / 2 + saw t := by
  unfold saw; ring

theorem saw_add_two (t : ℝ) : saw (t + 2) = saw t := by
  unfold saw
  have h : (t + 2 + 1) / 2 = (t + 1) / 2 + 1 := by ring
  rw [h, Int.floor_add_one]
  push_cast
  ring

theorem saw_bound (t : ℝ) : -1/2 < saw t ∧ saw t ≤ 1/2 := by
  unfold saw
  have h1 := Int.floor_le ((t + 1) / 2)
  have h2 := Int.lt_floor_add_one ((t + 1) / 2)
  constructor <;> linarith

theorem abs_saw_le (t : ℝ) : |saw t| ≤ 1/2 := by
  obtain ⟨h1, h2⟩ := saw_bound t
  exact abs_le.mpr ⟨by linarith, h2⟩

theorem saw_eq_on (t : ℝ) (h0 : -1 ≤ t) (h1 : t < 1) : saw t = -t / 2 := by
  unfold saw
  have h : ⌊(t + 1) / 2⌋ = 0 := by
    rw [Int.floor_eq_zero_iff, Set.mem_Ico]
    constructor <;> linarith
  rw [h]
  simp

/-- Finite form of Theorem A(i): |Σ 2 a_i g(t_i)| ≤ Σ a_i. -/
theorem remainder_partial_bound {ι : Type*} (S : Finset ι) (a t : ι → ℝ)
    (ha : ∀ i, 0 ≤ a i) :
    |∑ i ∈ S, 2 * a i * saw (t i)| ≤ ∑ i ∈ S, a i := by
  calc |∑ i ∈ S, 2 * a i * saw (t i)|
      ≤ ∑ i ∈ S, |2 * a i * saw (t i)| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ S, a i := by
        apply Finset.sum_le_sum
        intro i _
        have hs := abs_saw_le (t i)
        have hai := ha i
        rw [abs_mul, abs_of_nonneg (by linarith : (0:ℝ) ≤ 2 * a i)]
        nlinarith [mul_nonneg hai (by linarith : (0:ℝ) ≤ 1/2 - |saw (t i)|)]

/-- Distinct frequencies (Theorems A(ii), C(ii)): q^k ≠ p^l for p ≠ q, l ≠ 0. -/
theorem prime_pow_ne {p q k l : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hpq : p ≠ q) (hl : l ≠ 0) : q ^ k ≠ p ^ l := by
  intro h
  have hdvd : p ∣ q ^ k := by rw [h]; exact dvd_pow_self p hl
  exact hpq ((Nat.prime_dvd_prime_iff_eq hp hq).mp (hp.dvd_of_dvd_pow hdvd))

/-- Period integrals: mean 0 and mean square 1/12 of g on [−1, 1). -/
theorem saw_mean_zero : ∫ t in (-1:ℝ)..1, (-t / 2) = 0 := by
  rw [intervalIntegral.integral_div, intervalIntegral.integral_neg, integral_id]
  norm_num

theorem saw_mean_square : (1/2 : ℝ) * ∫ t in (-1:ℝ)..1, (t / 2) ^ 2 = 1 / 12 := by
  have : (fun t : ℝ => (t / 2) ^ 2) = fun t => t ^ 2 / 4 := by
    funext t; ring
  rw [this, intervalIntegral.integral_div, integral_pow]
  norm_num

end VortexChebyshev
