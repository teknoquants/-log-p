/-- Number of odd integers m with 1 ≤ m ≤ n. -/
def oddCount : Nat → Nat
  | 0 => 0
  | n + 1 => oddCount n + (if (n + 1) % 2 = 1 then 1 else 0)

theorem oddCount_eq : ∀ n : Nat, oddCount n = (n + 1) / 2
  | 0 => rfl
  | n + 1 => by
      rw [oddCount, oddCount_eq n]
      split <;> omega

/-- 2·oddCount n − n ∈ {0, 1}: the integer shadow of the sawtooth bound. -/
theorem two_oddCount_sub (n : Nat) : 2 * oddCount n = n ∨ 2 * oddCount n = n + 1 := by
  rw [oddCount_eq]; omega
