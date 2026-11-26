import Std
open Lean.Grind

namespace Qutrit

/-- Entrywise real and imaginary parts of the complexified contraction. -/
def contract {V K : Type} [CommRing K] (b : V → V → K) (x y : V) : K × K :=
  (b x x + b y y, b x y - b y x)

/-- A partial-transpose-fixed block tensor has a symmetric bilinear form in
the first-party indices for each fixed pair of second-party indices. -/
theorem realReduction {V K : Type} [CommRing K] (b : V → V → K)
    (symm : ∀ x y, b x y = b y x) (x y : V) :
    contract b x y = (b x x + b y y, 0) := by
  unfold contract
  rw [symm x y, AddCommGroup.sub_self]

/-- Vanishing of the imaginary coefficient for every pair forces symmetry. -/
theorem contractionNeedsSymmetry {V K : Type} [CommRing K] (b : V → V → K)
    (h : ∀ x y, (contract b x y).2 = 0) (x y : V) : b x y = b y x := by
  have d : b x y - b y x = 0 := h x y
  calc
    b x y = (b x y - b y x) + b y x := AddCommGroup.sub_add_cancel.symm
    _ = b y x := by rw [d, Semiring.add_comm, Semiring.add_zero]

/-- Compression reweights padded noise odds D*a : 27*b to base odds a : b.
This is the division-free equality of the two normalized noise fractions. -/
theorem paddingTrue (d a b : Nat) :
    (27*(d*a))*(a+b) = a*(27*(d*a)+d*(27*b)) := by
  simp only [Nat.mul_add]
  ac_rfl

/-- The inverse map sends base odds a:b to D*a:27*b. -/
theorem paddingInverse (d a b : Nat) :
    (d*(27*a))*(a+b) = a*(d*(27*a)+27*(d*b)) := by
  simp only [Nat.mul_add]
  ac_rfl

/-- At t = D*a / ((D-13)*b), the canonical trace t*(D-13)/D equals a/b.
Writing D=27+n also records the count of shell states. -/
theorem paddingCanonical (n a b : Nat) :
    ((27+n)*a)*(14+n)*b = ((14+n)*b)*(27+n)*a := by ac_rfl

/-- Clearing the two positive LDL pivots reconstructs a Schur numerator. -/
theorem schurReconstruction (old pivot entry cross next : Int)
    (h : old * next = pivot * entry - cross) :
    old * next + cross = pivot * entry := by
  rw [h, Int.sub_add_cancel]

/-- Complex multiplication in real coordinates, followed by conjugation of the
first input. This is the scalar coefficient of a matrix block. -/
def times {K : Type} [CommRing K] (z w : K × K) : K × K :=
  (z.1*w.1-z.2*w.2, z.1*w.2+z.2*w.1)

theorem conjugationExpansion {K : Type} [CommRing K] (a b c d : K) :
    times (a,-b) (c,d) = (a*c+b*d,a*d-b*c) := by
  simp only [times, Ring.neg_mul, Ring.sub_eq_add_neg, AddCommGroup.neg_neg]

structure Triple (K : Type) where
  a : K
  b : K
  c : K

/-- The six independent entries of a symmetric 3 by 3 coefficient matrix. -/
def form3 {K : Type} [CommRing K] (d h x y : Triple K) : K :=
  d.a*(x.a*y.a) + d.b*(x.b*y.b) + d.c*(x.c*y.c)
    + h.a*(x.a*y.b+x.b*y.a) + h.b*(x.a*y.c+x.c*y.a) + h.c*(x.b*y.c+x.c*y.b)

theorem form3Symmetric {K : Type} [CommRing K] (d h x y : Triple K) :
    form3 d h x y = form3 d h y x := by
  simp only [form3, CommSemiring.mul_comm, Semiring.add_comm]

theorem realQutritBlock {K : Type} [CommRing K] (d h x y : Triple K) :
    contract (form3 d h) x y = (form3 d h x x + form3 d h y y,0) :=
  realReduction _ (form3Symmetric d h) x y

theorem realSkewZero {K : Type} [CommRing K] (x y : K) : x*y-y*x = 0 := by
  rw [CommSemiring.mul_comm x y, AddCommGroup.sub_self]

/-- Unnormalized (1,i) has squared norm two and J-expectation -2i.
The double product has expectation numerator -4. -/
theorem skewCounterexample :
    (let a := times ((1:Int),0) (0,-1)
     let b := times ((0:Int),-1) (1,0)
     let e := (a.1+b.1,a.2+b.2)
     e = (0,-2) ∧ times e e = (-4,0)) := by
  exact ⟨rfl,rfl⟩

/-- The denominator-cleared two-variable Schur square identity. Moving the
last summand to the right gives the determinant times x squared. -/
theorem schurSquare {K : Type} [CommRing K] (p a b x y : K) :
    p*(a*x*x + (b*x*y+b*x*y) + p*y*y) + (b*b)*(x*x) =
      (p*a)*(x*x) + (b*x+p*y)*(b*x+p*y) := by
  simp only [Semiring.left_distrib, CommSemiring.mul_comm, CommSemiring.mul_left_comm,
             Semiring.add_assoc, Semiring.add_comm, AddCommMonoid.add_left_comm]

private theorem divTimes {K : Type} [Field K] (a b : K) (hb : b ≠ 0) :
    a/b*b = a := by
  rw [Field.div_eq_mul_inv, Semiring.mul_assoc, Field.inv_mul_cancel hb, Semiring.mul_one]

private theorem cancelRight {K : Type} [Field K] (a b c : K) (hc : c ≠ 0)
    (h : a*c = b*c) : a = b := by
  have eq := congrArg (fun x => x*c⁻¹) h
  simpa only [Semiring.mul_assoc, Field.mul_inv_cancel hc, Semiring.mul_one] using eq

private theorem fractionOfCross {K : Type} [Field K] (a b c d : K)
    (hb : b ≠ 0) (hd : d ≠ 0) (h : a*d = c*b) : a/b = c/d := by
  apply cancelRight _ _ b hb
  rw [divTimes _ _ hb]
  apply cancelRight _ _ d hd
  calc
    a*d = c*b := h
    _ = ((c/d)*d)*b := by rw [divTimes _ _ hd]
    _ = ((c/d)*b)*d := by rw [Semiring.mul_assoc, Semiring.mul_assoc, CommSemiring.mul_comm d b]

/-- If the base noise and signal masses are a and b, the padded masses are
D*a and 27*b. Normalizing the local compression returns the base fraction. -/
theorem paddingTrueFraction {K : Type} [Field K] (d a b : K)
    (h₁ : 27*(d*a)+d*(27*b) ≠ 0) (h₂ : a+b ≠ 0) :
    27*(d*a)/(27*(d*a)+d*(27*b)) = a/(a+b) := by
  apply fractionOfCross _ _ _ _ h₁ h₂
  simp only [Semiring.left_distrib, Semiring.right_distrib, Semiring.mul_assoc,
             CommSemiring.mul_comm, CommSemiring.mul_left_comm]

/-- Actual zero of the padded canonical witness expectation in a field. -/
theorem paddedCanonicalRoot {K : Type} [Field K] (d e : K)
    (hd : d ≠ 0) (hr : d-13 ≠ 0) :
    (d*e/(d-13))*(d-13)/d-e = 0 := by
  rw [divTimes _ _ hr, CommSemiring.mul_comm d e, Field.div_eq_mul_inv,
      Semiring.mul_assoc, Field.mul_inv_cancel hd, Semiring.mul_one, AddCommGroup.sub_self]

end Qutrit
