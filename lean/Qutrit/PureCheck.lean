import Qutrit.Primal

namespace Qutrit

structure Atom where
  cut : Nat
  u : Array Int
  v : Array Int

def Atom.amp (r : Atom) (p : Nat) : List Int :=
  let (i,a) := localPair r.cut p
  if r.u.size == 3 then [r.u[i]!*r.v[a]!] else
    [r.u[i]!*r.v[a]!-r.u[3+i]!*r.v[9+a]!, r.u[i]!*r.v[9+a]!+r.u[3+i]!*r.v[a]!]

def sameDigits : List Int → List Int → Bool
  | [], [] => true
  | a::as', b::bs' => ieq a b && sameDigits as' bs'
  | _, _ => false

def inner : List Int → List Int → Int
  | a::as', b::bs' => a*b+inner as' bs'
  | _, _ => 0

def validAtom (r : Atom) : Bool :=
  r.cut < 3 && (r.u.size == 3 || r.u.size == 6) && r.v.size == 3*r.u.size

def dominant (b : Block) : Bool :=
  b.cut < 3 && b.direction.size == 3 && b.upper.size == 45 && tabulate 9 (fun i =>
    ipos (b.k i i - sm 9 (fun j => if i == j then 0 else Int.ofNat (b.k i j).natAbs)))

def tightRow (rows : Array (List Int)) (res : Array Block)
    (coef scale num den : Int) (p : Nat) : Bool :=
  tabulate 27 (fun q => ieq
    (2520*den*(coef*inner rows[p]! rows[q]! + primalEntry res p q))
    (scale*(complement p q*den + if p == q then 2520*num else 0)))

end Qutrit
