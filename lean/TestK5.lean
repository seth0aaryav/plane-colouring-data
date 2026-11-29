import Colouring
open Std.Tactic.BVDecide Plane

def k5edges : List (Nat × Nat) := [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]

def k5proof : Array LRAT.IntAction := parseProof (include_str "test/k5_r.lrat")

theorem k5_unsat : (colourCNF 5 k5edges).Unsat :=
  LRAT.check_sound k5proof (colourCNF 5 k5edges) (by native_decide)

/-- K5 has no proper 4-colouring, via a solver proof checked by Lean's verified LRAT checker. -/
theorem k5_not_4_colourable : ∀ f : Nat → Fin 4, ∃ e ∈ k5edges, f e.1 = f e.2 :=
  no_proper_colouring 5 k5edges k5_unsat

#print axioms k5_not_4_colourable
