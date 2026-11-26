import Qutrit.Projector

namespace Qutrit

/-- Indices for a qutrit and its complement, in the physical ABC order. -/
def localPair (cut p : Nat) : Nat × Nat :=
  match cut with
  | 0 => (p/9, p%9)
  | 1 => ((p/3)%3, (p/9)*3+p%3)
  | _ => (p%3, p/3)

structure Block where
  cut : Nat
  direction : Array Int
  upper : Array Int

def Block.dim (b : Block) := 3*b.direction.size

def Block.k (b : Block) (i j : Nat) : Int :=
  let a := min i j
  let z := max i j
  b.upper[a*b.dim-a*(a-1)/2+z-a]!

/-- Entry of the conjugation-averaged Gaussian-rational product block.
Six integers encode three real and three imaginary components. -/
def Block.entry (b : Block) (p q : Nat) : Int :=
  let (i,a) := localPair b.cut p
  let (j,c) := localPair b.cut q
  let x := b.direction
  if x.size == 3 then x[i]! * x[j]! * b.k a c else
    (x[i]!*x[j]! + x[3+i]!*x[3+j]!)*(b.k a c + b.k (9+a) (9+c))
      + (x[3+i]!*x[j]! - x[i]!*x[3+j]!)*(b.k a (9+c)-b.k (9+a) c)

/-- Value of the integer covariance reconstructed from all blocks. -/
def primalEntry (terms : Array Block) (p q : Nat) : Int :=
  terms.foldl (fun total b => total + b.entry p q) 0

def primalRow (terms : Array Block) (scale sNum sDen : Int) (p : Nat) : Bool :=
  tabulate 27 (fun q => ieq (2520*sDen*primalEntry terms p q)
    (scale*(complement p q * sDen + if p == q then 2520*sNum else 0)))

end Qutrit
