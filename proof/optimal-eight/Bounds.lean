/- QArena tri96-k8-p1000. Kernel arithmetic over the displayed spectra and
   the incidence bounds in the written proof. The search is outside Lean. -/
namespace Eight

theorem harmful_pair (accepted bad : Nat) (positive : 0 < accepted)
    (pairBound : accepted ≤ (1 + 999^2) * bad)
    (ceiling : 1000000 * bad ≤ accepted) : False := by
  omega

theorem missingDirection55 (directions : Nat) (many : 1023 ≤ directions)
    (cover : 2 * directions ≤ 1540) : False := by
  omega

theorem parityCoset (b : Nat) (size : b ≤ 56)
    (cross : 768 + 2*b ≤ b*(56-b)) : False := by
  have nonneg : 0 ≤ ((b : Int)-27)*((b : Int)-27) := by
    by_cases le : (b : Int) ≤ 27
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    · exact Int.mul_nonneg (by omega) (by omega)
  have identity : (b : Int) * (56-b) = 729 + 2*b - ((b : Int)-27)*((b : Int)-27) := by
    simp only [Int.mul_sub, Int.sub_mul]
    rw [Int.mul_comm (b : Int) 56, Int.mul_comm (b : Int) 27]
    omega
  have shifted : (b : Int) * (56-b) = ((b*(56-b) : Nat) : Int) := by
    rw [Int.natCast_mul, Int.natCast_sub size]
    rfl
  omega

theorem excessFive (b y : Nat) (pos : 1 ≤ b) (small : b ≤ 5)
    (square : 8*b + 16*y = 64) (squares : y = 0 ∨ y = 1 ∨ 4 ≤ y) : False := by
  omega

theorem largeRank56 (outside : Nat) (incidence : 3*236 + outside ≤ 1540)
    (lower : 1023-56 ≤ outside ∨ 2*(511-56) ≤ outside ∨
        4*(255-56)+256 ≤ outside) : False := by
  omega

set_option maxRecDepth 100000
set_option maxHeartbeats 3000000

def stabilizer : Nat :=
  1 * 499^0 * 500^56 +
  12 * 499^22 * 500^34 +
  4 * 499^24 * 500^32 +
  12 * 499^26 * 500^30 +
  48 * 499^28 * 500^28 +
  36 * 499^30 * 500^26 +
  11 * 499^32 * 500^24 +
  4 * 499^34 * 500^22

def entire : Nat :=
  1 * 499^0 * 500^56 +
  6 * 499^7 * 500^49 +
  16 * 499^14 * 500^42 +
  6 * 499^15 * 500^41 +
  28 * 499^16 * 500^40 +
  60 * 499^17 * 500^39 +
  100 * 499^18 * 500^38 +
  172 * 499^19 * 500^37 +
  300 * 499^20 * 500^36 +
  556 * 499^21 * 500^35 +
  916 * 499^22 * 500^34 +
  1438 * 499^23 * 500^33 +
  2019 * 499^24 * 500^32 +
  2586 * 499^25 * 500^31 +
  3064 * 499^26 * 500^30 +
  3368 * 499^27 * 500^29 +
  3496 * 499^28 * 500^28 +
  3368 * 499^29 * 500^27 +
  3064 * 499^30 * 500^26 +
  2586 * 499^31 * 500^25 +
  2019 * 499^32 * 500^24 +
  1438 * 499^33 * 500^23 +
  916 * 499^34 * 500^22 +
  556 * 499^35 * 500^21 +
  300 * 499^36 * 500^20 +
  172 * 499^37 * 500^19 +
  100 * 499^38 * 500^18 +
  60 * 499^39 * 500^17 +
  28 * 499^40 * 500^16 +
  6 * 499^41 * 500^15 +
  16 * 499^42 * 500^14 +
  6 * 499^49 * 500^7 +
  1 * 499^56 * 500^0

def costNum : Nat := 1862645149230957031250000000000000000000000000000000000000000000000000000000000000000000000000
def costDen : Nat := 251593566880828295360551722802381414889952821774568738981243491370109085511466203007662988643
def errorNum : Nat := 420684194896765711307671767779283806273840588123832905089336704361950780782406117685127349518119285224681472489814425450292735374669025999
def errorDen : Nat := 1726771182969087150240853884627705665850496553983664222358628948027979840694317016845703125000000000000000000000000000000000000000000000000000000

theorem diagnostic : 0 < stabilizer ∧ entire ≤ 256*stabilizer ∧
    7 * 128 * 500^56 * costDen = stabilizer * costNum ∧
    (256*stabilizer - entire)*errorDen = 256*stabilizer*errorNum ∧
    1000000*errorNum < errorDen := by
  decide +kernel

theorem largerLength :
    56 * (1000^96 - 57*999^95) * (128*500^56) <
    57 * stabilizer * 1000^96 := by
  decide +kernel

theorem beatsBaseline :
    500^56 + 28*499^24*500^32 + 64*499^28*500^28 + 35*499^32*500^24 <
    stabilizer := by
  decide +kernel

theorem minimumMass :
    (999^56 + 240*999^53 + 2946*999^52) * (128*500^56) ≤
    stabilizer * 1000^56 := by
  decide +kernel

end Eight
