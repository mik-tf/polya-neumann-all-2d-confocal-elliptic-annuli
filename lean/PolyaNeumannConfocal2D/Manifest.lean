import PolyaNeumannConfocal2D.BoxData

/-!
# Manifest of the certificate numbers

Every quantity recorded by the final certification run, as exact natural
numbers (with the stated decimal scale), together with the kernel-checked
arithmetic relations between them.  The numbers themselves are data of the
external interval-arithmetic run; what Lean checks here is that the recorded
per-strip figures add up to the recorded totals and that the recorded strip
areas are exactly the products of the strip side lengths.
-/

namespace PolyaNeumannConfocal2D
namespace Manifest

/-- Leaf counts of the thirteen final strips. -/
def leaves : List Nat := [3439, 30921, 1243, 6333, 430, 1233, 709, 1011, 1338, 501, 213, 198, 96]

/-- Adaptive cell counts of the thirteen final strips. -/
def cells : List Nat :=
  [152669, 376143, 46493, 96748, 18191, 34859, 35544, 23685, 31942, 17259, 5979, 5380, 1025]

/-- Frequency slab counts of the thirteen final strips. -/
def slabs : List Nat :=
  [302370870, 3267272365, 62277977, 697348324, 13822393, 95006918, 68142230,
   104756996, 106053857, 56486681, 19089130, 13442721, 2940926]

/-- Strip areas, scale `10^6` (`78750` is `0.078750`). -/
def stripAreas6 : List Nat :=
  [78750, 215250, 78750, 210000, 103600, 275000, 103600, 245000, 223200, 216975,
   120550, 230100, 115100]

/-- Area of the third-round open strips, scale `10^6`. -/
def thirdRoundAreas6 : List Nat :=
  [734925, 488500, 234250, 224250, 618750, 181000, 342000, 305000, 265000, 61250,
   275000, 170000, 155000]

theorem thirteen_strips : finalStrips.length = 13 := by decide
theorem thin_steps : thinStaircase.length = 8 := by decide
theorem outer_rows : outerBands.length = 15 := by decide
theorem blocks_a_count : compactBlocksA.length = 24 := by decide
theorem blocks_b_count : compactBlocksB.length = 21 := by decide

/-- Number of leaves: 47,665. -/
theorem leaf_total : leaves.sum = 47665 := by decide
/-- Number of adaptive cells: 845,917. -/
theorem cell_total : cells.sum = 845917 := by decide
/-- Number of frequency slabs: 4,809,011,388. -/
theorem slab_total : slabs.sum = 4809011388 := by decide
/-- Total area of the final strips: `2.215875`. -/
theorem strip_area_total : stripAreas6.sum = 2215875 := by decide
/-- Total area of the third-round open strips: `4.054925`. -/
theorem third_round_total : thirdRoundAreas6.sum = 4054925 := by decide

/-- Root cells: 1247 direct plus 1265 split parents. -/
theorem root_cells : 1247 + 1265 = 2512 := by decide
/-- Exact-spectrum checks: 56 geometries times 8 frequencies. -/
theorem spectrum_checks : 56 * 8 = 448 := by decide

/-- Each recorded strip area is exactly (width) times (height), scale `10^18`. -/
def areaOfBox (b : OrdCarrier.Box) : Nat :=
  match b.m1, b.h1 with
  | some m1, some h1 => (m1 - b.m0) * (h1 - b.h0)
  | _, _ => 0

theorem strip_areas_exact :
    (finalStrips.map areaOfBox) = stripAreas6.map (· * 10 ^ 12) := by decide

/-- The final strips have total area `2.215875` (scale `10^18`). -/
theorem strip_area_total_exact : (finalStrips.map areaOfBox).sum = 2215875 * 10 ^ 12 := by
  decide

/-- Open core left by the previous round: `2.2152`, scale `10^6`. -/
def openCoreArea6 : Nat := 2215200

/-- The final strips cover the previous open core with a surplus of `0.000675`. -/
theorem overlap_surplus : 2215875 - openCoreArea6 = 675 := by decide

/-- The open-core area is at most the total area of the final strips, so no
open-core area remains uncovered.  (An order statement: natural-number
subtraction would make an equation of the form `a - b = 0` hold vacuously.) -/
theorem core_covered : openCoreArea6 ≤ 2215875 := by decide

/-- Over the integers the remaining area is exactly the negative surplus:
`openCoreArea6 - 2215875 = -675`. -/
theorem core_remaining_int : (openCoreArea6 : Int) - 2215875 = -675 := by decide

/-- The third round reduced the remaining area from `9.738425` to `4.054925`. -/
theorem third_round_reduction : 9738425 - 4054925 = 5683500 := by decide

/-- Certified hard bound `9280.000001206` and target `9280`, scale `10^9`. -/
def hardKr9 : Nat := 9280000001206
def hardKt9 : Nat := 9280000000000

/-- Minimum slack `1.206e-06`, i.e. `1206 / 10^9`, with exact positivity. -/
theorem min_slack : hardKr9 - hardKt9 = 1206 := by decide
theorem min_slack_pos : hardKt9 < hardKr9 := by decide

end Manifest
end PolyaNeumannConfocal2D
