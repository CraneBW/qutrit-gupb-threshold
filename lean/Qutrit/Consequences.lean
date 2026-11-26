import Qutrit.RealPrimal
import Qutrit.TightPrimal

namespace Qutrit

private theorem getCheck {n : Nat} {f : Nat → Bool} (h : tabulate n f = true)
    (i : Fin n) : f i = true := List.all_eq_true.mp h i (List.mem_range.mpr i.isLt)

private theorem digitsSound (xs ys : List Int) (h : sameDigits xs ys = true) : xs = ys := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => rfl
    | cons a as' => contradiction
  | cons a as' ih =>
    cases ys with
    | nil => contradiction
    | cons b bs =>
      have pair : ieq a b = true ∧ sameDigits as' bs = true := Bool.and_eq_true_iff.mp h
      rw [ieqSound a b pair.1, ih bs pair.2]

theorem projectorEntries (p q : Fin 27) :
    pn p q = sm 14 (fun i => weights[i]! * psi i p * psi i q) :=
  ieqSound _ _ (getCheck (getCheck projectorFromTable p) q)

theorem projectorIdempotence (p q : Fin 27) :
    sm 27 (fun i => pn p i * pn i q) = 2520 * pn p q :=
  ieqSound _ _ (getCheck (getCheck projectorSquares p) q)

theorem realPrimalEntry (p q : Fin 27) :
    2520*primalDen*primalEntry realBlocks p q =
      primalScale*(complement p q*primalDen + if (p.val == q.val) then 2520*primalNum else 0) :=
  ieqSound _ _ (getCheck (realPrimalMatrix p) q)

private theorem factorRow (p : Fin 27) :
    tightAtoms.toList.flatMap (fun r => r.amp p) = tightRows[p.val]! :=
  digitsSound _ _ (getCheck tightRowsFromFactors p)

/-- Entrywise density equality with Gaussian-integer factors as the inputs. -/
theorem exactBiseparableMatrix (p q : Fin 27) :
    2520*tightDen*
      (tightCoef*inner (tightAtoms.toList.flatMap (fun r => r.amp p))
                       (tightAtoms.toList.flatMap (fun r => r.amp q)) +
        primalEntry tightReserve p q) =
      tightScale*(complement p q*tightDen + if (p.val == q.val) then 2520*tightNum else 0) := by
  rw [factorRow p, factorRow q]
  exact ieqSound _ _ (getCheck (tightPrimalMatrix p) q)

end Qutrit
