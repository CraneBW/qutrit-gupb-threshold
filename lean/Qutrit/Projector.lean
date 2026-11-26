import Qutrit.Data

set_option maxHeartbeats 0
set_option maxRecDepth 100000

namespace Qutrit

def ieq : Int → Int → Bool
  | .ofNat a, .ofNat b | .negSucc a, .negSucc b => a == b
  | _, _ => false

theorem ieqSound (a b : Int) (h : ieq a b = true) : a = b := by
  match a, b with
  | .ofNat _, .ofNat _ => exact congrArg Int.ofNat (Nat.eq_of_beq_eq_true h)
  | .negSucc _, .negSucc _ => exact congrArg Int.negSucc (Nat.eq_of_beq_eq_true h)
  | .ofNat _, .negSucc _ | .negSucc _, .ofNat _ => contradiction

def ipos : Int → Bool
  | .ofNat (_+1) => true
  | _ => false

def tabulate (n : Nat) (f : Nat → Bool) : Bool := (List.range n).all f
def sm (n : Nat) (f : Nat → Int) : Int := ((List.range n).map f).sum
def xyz (p : Nat) := #[p/9, (p/3)%3, p%3]
def psi (i p : Nat) : Int :=
  let z := xyz p
  let row := localData[i]!
  row[0]![z[0]!]! * row[1]![z[1]!]! * row[2]![z[2]!]!
def pn (p q : Nat) : Int := numerator[p]![q]!
def complement (p q : Nat) := (if p == q then (2520 : Int) else 0) - pn p q
def swapCoord (k p q : Nat) : Nat :=
  let step := #[9,3,1][k]!
  p - ((p/step)%3)*step + ((q/step)%3)*step

theorem orthogonalTable : tabulate 14 (fun i => tabulate 14 (fun j =>
    let g := sm 27 (fun n => psi i n * psi j n)
    if i == j then ipos g && ieq (weights[i]! * g) 2520 else ieq g 0)) = true := by
  decide +kernel

theorem projectorFromTable : tabulate 27 (fun p => tabulate 27 (fun q =>
    ieq (pn p q) (sm 14 (fun i => weights[i]! * psi i p * psi i q)))) = true := by
  decide +kernel

theorem projectorSquares : tabulate 27 (fun p => tabulate 27 (fun q =>
    ieq (sm 27 (fun j => pn p j * pn j q)) (2520 * pn p q))) = true := by
  decide +kernel

theorem projectorTrace : sm 27 (fun j => pn j j) = 2520 * 14 := by decide +kernel

theorem pptTable : tabulate 3 (fun k => tabulate 27 (fun p => tabulate 27 (fun q =>
    ieq (complement p q) (complement (swapCoord k p q) (swapCoord k q p))))) = true := by
  decide +kernel

private theorem atIndex {n : Nat} {f : Nat → Bool} (h : tabulate n f = true)
    (i : Fin n) : f i = true := List.all_eq_true.mp h i (List.mem_range.mpr i.isLt)

theorem pptInvariance (k : Fin 3) (p q : Fin 27) :
    complement p q = complement (swapCoord k p q) (swapCoord k q p) :=
  ieqSound _ _ (atIndex (atIndex (atIndex pptTable k) p) q)

end Qutrit
