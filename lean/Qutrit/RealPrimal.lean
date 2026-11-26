import Qutrit.RealBlocks

set_option maxHeartbeats 0
set_option maxRecDepth 1000000

namespace Qutrit

private theorem row0 : primalRow realBlocks primalScale primalNum primalDen 0 = true := by
  decide +kernel

private theorem row1 : primalRow realBlocks primalScale primalNum primalDen 1 = true := by
  decide +kernel

private theorem row2 : primalRow realBlocks primalScale primalNum primalDen 2 = true := by
  decide +kernel

private theorem row3 : primalRow realBlocks primalScale primalNum primalDen 3 = true := by
  decide +kernel

private theorem row4 : primalRow realBlocks primalScale primalNum primalDen 4 = true := by
  decide +kernel

private theorem row5 : primalRow realBlocks primalScale primalNum primalDen 5 = true := by
  decide +kernel

private theorem row6 : primalRow realBlocks primalScale primalNum primalDen 6 = true := by
  decide +kernel

private theorem row7 : primalRow realBlocks primalScale primalNum primalDen 7 = true := by
  decide +kernel

private theorem row8 : primalRow realBlocks primalScale primalNum primalDen 8 = true := by
  decide +kernel

private theorem row9 : primalRow realBlocks primalScale primalNum primalDen 9 = true := by
  decide +kernel

private theorem row10 : primalRow realBlocks primalScale primalNum primalDen 10 = true := by
  decide +kernel

private theorem row11 : primalRow realBlocks primalScale primalNum primalDen 11 = true := by
  decide +kernel

private theorem row12 : primalRow realBlocks primalScale primalNum primalDen 12 = true := by
  decide +kernel

private theorem row13 : primalRow realBlocks primalScale primalNum primalDen 13 = true := by
  decide +kernel

private theorem row14 : primalRow realBlocks primalScale primalNum primalDen 14 = true := by
  decide +kernel

private theorem row15 : primalRow realBlocks primalScale primalNum primalDen 15 = true := by
  decide +kernel

private theorem row16 : primalRow realBlocks primalScale primalNum primalDen 16 = true := by
  decide +kernel

private theorem row17 : primalRow realBlocks primalScale primalNum primalDen 17 = true := by
  decide +kernel

private theorem row18 : primalRow realBlocks primalScale primalNum primalDen 18 = true := by
  decide +kernel

private theorem row19 : primalRow realBlocks primalScale primalNum primalDen 19 = true := by
  decide +kernel

private theorem row20 : primalRow realBlocks primalScale primalNum primalDen 20 = true := by
  decide +kernel

private theorem row21 : primalRow realBlocks primalScale primalNum primalDen 21 = true := by
  decide +kernel

private theorem row22 : primalRow realBlocks primalScale primalNum primalDen 22 = true := by
  decide +kernel

private theorem row23 : primalRow realBlocks primalScale primalNum primalDen 23 = true := by
  decide +kernel

private theorem row24 : primalRow realBlocks primalScale primalNum primalDen 24 = true := by
  decide +kernel

private theorem row25 : primalRow realBlocks primalScale primalNum primalDen 25 = true := by
  decide +kernel

private theorem row26 : primalRow realBlocks primalScale primalNum primalDen 26 = true := by
  decide +kernel

theorem realPrimalMatrix (p : Fin 27) :
    primalRow realBlocks primalScale primalNum primalDen p = true := by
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
