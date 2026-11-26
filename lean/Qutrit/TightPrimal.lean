import Qutrit.TightData

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Qutrit

theorem tightRaysAndReserve :
    (tightAtoms.all validAtom && tightReserve.all dominant &&
     ipos tightCoef && ipos tightScale && ipos tightNum && ipos tightDen) = true := by
  decide +kernel

theorem tightRowsFromFactors : tabulate 27 (fun p =>
    sameDigits (tightAtoms.toList.flatMap (fun r => r.amp p)) tightRows[p]!) = true := by
  decide +kernel

private theorem row0 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 0 = true := by
  decide +kernel

private theorem row1 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 1 = true := by
  decide +kernel

private theorem row2 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 2 = true := by
  decide +kernel

private theorem row3 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 3 = true := by
  decide +kernel

private theorem row4 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 4 = true := by
  decide +kernel

private theorem row5 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 5 = true := by
  decide +kernel

private theorem row6 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 6 = true := by
  decide +kernel

private theorem row7 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 7 = true := by
  decide +kernel

private theorem row8 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 8 = true := by
  decide +kernel

private theorem row9 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 9 = true := by
  decide +kernel

private theorem row10 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 10 = true := by
  decide +kernel

private theorem row11 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 11 = true := by
  decide +kernel

private theorem row12 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 12 = true := by
  decide +kernel

private theorem row13 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 13 = true := by
  decide +kernel

private theorem row14 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 14 = true := by
  decide +kernel

private theorem row15 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 15 = true := by
  decide +kernel

private theorem row16 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 16 = true := by
  decide +kernel

private theorem row17 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 17 = true := by
  decide +kernel

private theorem row18 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 18 = true := by
  decide +kernel

private theorem row19 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 19 = true := by
  decide +kernel

private theorem row20 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 20 = true := by
  decide +kernel

private theorem row21 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 21 = true := by
  decide +kernel

private theorem row22 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 22 = true := by
  decide +kernel

private theorem row23 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 23 = true := by
  decide +kernel

private theorem row24 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 24 = true := by
  decide +kernel

private theorem row25 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 25 = true := by
  decide +kernel

private theorem row26 : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen 26 = true := by
  decide +kernel

theorem tightPrimalMatrix (p : Fin 27) :
    tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen p = true := by
  rcases p with ⟨n,h⟩
  match n,h with
  | 0,_ => exact row0
  | 1,_ => exact row1
  | 2,_ => exact row2
  | 3,_ => exact row3
  | 4,_ => exact row4
  | 5,_ => exact row5
  | 6,_ => exact row6
  | 7,_ => exact row7
  | 8,_ => exact row8
  | 9,_ => exact row9
  | 10,_ => exact row10
  | 11,_ => exact row11
  | 12,_ => exact row12
  | 13,_ => exact row13
  | 14,_ => exact row14
  | 15,_ => exact row15
  | 16,_ => exact row16
  | 17,_ => exact row17
  | 18,_ => exact row18
  | 19,_ => exact row19
  | 20,_ => exact row20
  | 21,_ => exact row21
  | 22,_ => exact row22
  | 23,_ => exact row23
  | 24,_ => exact row24
  | 25,_ => exact row25
  | 26,_ => exact row26
  | n+27,h => omega

end Qutrit
