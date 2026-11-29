/-
A Lean-checked proof that Shukla's unit-distance graph G773 (arXiv:2611.06269) has no proper 4-colouring, and
hence that the plane cannot be coloured with 4 colours so that points at distance 1 get different colours.

Trusted: Lean's kernel, `native_decide` (Lean's compiler evaluates three Boolean checks below), and the reading of
the 16-integer coordinates as points of the plane (documented at `Plane.sqNum`). The SAT solver and drat-trim are
NOT trusted: their proof is re-checked by the verified LRAT checker of Lean's standard library
(`Std.Tactic.BVDecide.LRAT.check_sound`).
-/
import Colouring
import G773Data
open Std.Tactic.BVDecide Plane

/-- CaDiCaL 1.9.5's DRAT proof, converted to LRAT by drat-trim and renumbered (lean/renumber_lrat.py). -/
def g773proof : Array LRAT.IntAction := parseProof (include_str "g773/g773_r.lrat")

theorem g773_size : g773pts.size = 773 ∧ g773edges.length = 3817 := by native_decide

/-- Every listed edge joins two points at distance exactly 1 (exact integer arithmetic in Q(√3, √5, √11)). -/
theorem g773_edges_unit : g773edges.all (fun e => sqNum (diff g773pts[e.1]! g773pts[e.2]!) == unitSq) = true := by
  native_decide

theorem g773_e1 : (130, 204) ∈ g773edges := List.mem_of_elem_eq_true (by native_decide)
theorem g773_e2 : (130, 263) ∈ g773edges := List.mem_of_elem_eq_true (by native_decide)
theorem g773_e3 : (204, 263) ∈ g773edges := List.mem_of_elem_eq_true (by native_decide)

/-- The 4-colouring formula of G773, with the triangle 130, 204, 263 fixed to colours 0, 1, 2, is unsatisfiable. -/
theorem g773_cnf_unsat : (colourCNFfix 773 g773edges 130 204 263).Unsat :=
  LRAT.check_sound g773proof _ (by native_decide)

/-- G773 has no proper 4-colouring. -/
theorem g773_not_4_colourable : ∀ f : Nat → Fin 4, ∃ e ∈ g773edges, f e.1 = f e.2 :=
  no_proper_colouring_fix 773 g773edges 130 204 263 (Or.inl g773_e1) (Or.inl g773_e2) (Or.inl g773_e3) g773_cnf_unsat

/-- Main theorem: for every 4-colouring of the points (given by their exact coordinates), two of G773's points at
distance exactly 1 get the same colour. -/
theorem plane_not_4_colourable : ∀ col : Array Int → Fin 4,
    ∃ e ∈ g773edges, sqNum (diff g773pts[e.1]! g773pts[e.2]!) = unitSq ∧ col g773pts[e.1]! = col g773pts[e.2]! := by
  intro col
  obtain ⟨e, he, hc⟩ := g773_not_4_colourable (fun i => col g773pts[i]!)
  refine ⟨e, he, ?_, hc⟩
  have h := g773_edges_unit
  rw [List.all_eq_true] at h
  exact beq_iff_eq.mp (h e he)

#print axioms plane_not_4_colourable
