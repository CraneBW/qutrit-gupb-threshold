import Qutrit.Projector

namespace Qutrit

structure LineWitness where
  upper : Array Int
  num : Int
  den : Int

def LineWitness.entry (w : LineWitness) (p q : Nat) : Int :=
  let i := min p q
  let j := max p q
  w.upper[i*27-i*(i-1)/2+j-i]!

/-- The two signed expectations and the zero of their affine interpolation.
The first expectation has denominator 13*2520 and the second has denominator 27. -/
def LineWitness.check (w : LineWitness) : Bool :=
  let a := sm 27 (fun p => sm 27 (fun q => w.entry p q * complement p q))
  let b := sm 27 (fun p => w.entry p p)
  w.upper.size == 378 && ipos (-a) && ipos b && ipos w.num && ipos (w.den-w.num) &&
    ieq (27*(w.den-w.num)*a + (13*2520)*w.num*b) 0

end Qutrit
