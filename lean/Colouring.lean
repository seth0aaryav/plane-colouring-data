/-
Graph colouring as a CNF formula, and the bridge "formula unsatisfiable => no proper 4-colouring".

For a graph on vertices 0..n-1 with edge list E, atom 4*v + c means "vertex v has colour c" (c = 0..3).
The formula has, in this order (the same order as the DIMACS files written by our Python tools, so that the
clause ids of an LRAT proof match):
  * for each vertex v: the clause (4v) ∨ (4v+1) ∨ (4v+2) ∨ (4v+3);
  * for each edge (i, j) in E and each colour c = 0..3: the clause ¬(4i+c) ∨ ¬(4j+c).
-/
import Std.Tactic.BVDecide.LRAT.Checker
import Std.Tactic.BVDecide.LRAT.Parser

open Std.Sat Std.Tactic.BVDecide

namespace Plane

def vclause (v : Nat) : CNF.Clause Nat :=
  (((CNF.Clause.empty.add (4*v) true).add (4*v+1) true).add (4*v+2) true).add (4*v+3) true

def eclause (i j c : Nat) : CNF.Clause Nat :=
  (CNF.Clause.empty.add (4*i+c) false).add (4*j+c) false

def clauseList (n : Nat) (E : List (Nat × Nat)) : List (CNF.Clause Nat) :=
  (List.range n).map vclause ++ E.flatMap (fun e => [0, 1, 2, 3].map (eclause e.1 e.2))

def colourCNF (n : Nat) (E : List (Nat × Nat)) : CNF Nat := ⟨(clauseList n E).toArray⟩

/-- The assignment read off a colouring: atom 4v+c is true iff vertex v has colour c. -/
def assign (f : Nat → Fin 4) (x : Nat) : Bool := decide ((f (x / 4)).val = x % 4)

theorem assign_atom (f : Nat → Fin 4) (v c : Nat) (hc : c < 4) :
    assign f (4*v + c) = decide ((f v).val = c) := by
  have h1 : (4*v + c) / 4 = v := by omega
  have h2 : (4*v + c) % 4 = c := by omega
  simp [assign, h1, h2]

theorem vclause_eval (f : Nat → Fin 4) (v : Nat) : (vclause v).eval (assign f) = true := by
  have a0 := assign_atom f v 0 (by omega)
  have a1 := assign_atom f v 1 (by omega)
  have a2 := assign_atom f v 2 (by omega)
  have a3 := assign_atom f v 3 (by omega)
  simp only [Nat.add_zero] at a0
  simp only [vclause, CNF.Clause.eval_add, CNF.Clause.eval_empty, a0, a1, a2, a3]
  have := (f v).isLt
  by_cases h0 : (f v).val = 0 <;> by_cases h1 : (f v).val = 1 <;> by_cases h2 : (f v).val = 2 <;>
    simp_all <;> omega

theorem eclause_eval (f : Nat → Fin 4) (i j c : Nat) (hc : c < 4) (hne : f i ≠ f j) :
    (eclause i j c).eval (assign f) = true := by
  simp only [eclause, CNF.Clause.eval_add, CNF.Clause.eval_empty, assign_atom f i c hc, assign_atom f j c hc]
  by_cases hi : (f i).val = c <;> by_cases hj : (f j).val = c <;> simp_all
  exact hne (Fin.ext (by omega))

theorem colouring_sat (n : Nat) (E : List (Nat × Nat)) (f : Nat → Fin 4)
    (hf : ∀ e ∈ E, f e.1 ≠ f e.2) : (colourCNF n E).eval (assign f) = true := by
  simp only [CNF.eval, colourCNF, clauseList, List.all_toArray, List.all_append, List.all_map,
    List.all_flatMap, Bool.and_eq_true, List.all_eq_true]
  refine ⟨fun v _ => vclause_eval f v, fun e he c hc => ?_⟩
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hc
  simp only [Function.comp]
  rcases hc with rfl | rfl | rfl | rfl <;> exact eclause_eval f _ _ _ (by omega) (hf e he)

/-- If the colouring formula is unsatisfiable, every map from the vertices to 4 colours gives some edge
both ends the same colour: the graph has no proper 4-colouring. -/
theorem no_proper_colouring (n : Nat) (E : List (Nat × Nat)) (h : (colourCNF n E).Unsat) :
    ∀ f : Nat → Fin 4, ∃ e ∈ E, f e.1 = f e.2 := by
  intro f
  apply Classical.byContradiction
  intro hc
  have hf : ∀ e ∈ E, f e.1 ≠ f e.2 := fun e he heq => hc ⟨e, he, heq⟩
  have h1 := colouring_sat n E f hf
  have h2 := h (assign f)
  rw [h1] at h2
  exact Bool.noConfusion h2

/-- Parse an LRAT proof given as text (an empty proof on a parse error, which then fails the check). -/
def parseProof (s : String) : Array LRAT.IntAction :=
  match LRAT.parseLRATProof s.toUTF8 with
  | .ok p => p
  | .error _ => #[]

end Plane

namespace Plane

/-! ### Fixing a triangle's colours (symmetry breaking) -/

def unitClause (v c : Nat) : CNF.Clause Nat := CNF.Clause.empty.add (4*v + c) true

/-- The colouring formula plus unit clauses giving vertices t0, t1, t2 colours 0, 1, 2 (appended last, as in
our DIMACS files). -/
def colourCNFfix (n : Nat) (E : List (Nat × Nat)) (t0 t1 t2 : Nat) : CNF Nat :=
  ⟨(clauseList n E ++ [unitClause t0 0, unitClause t1 1, unitClause t2 2]).toArray⟩

/-- Rename colours so that a ↦ 0, b ↦ 1, c ↦ 2 (and the fourth colour ↦ 3). -/
def relabel (a b c : Fin 4) (x : Fin 4) : Fin 4 :=
  if x = a then 0 else if x = b then 1 else if x = c then 2 else 3

theorem relabel_inj : ∀ a b c x y : Fin 4, a ≠ b → a ≠ c → b ≠ c → relabel a b c x = relabel a b c y → x = y := by
  decide

theorem relabel_abc : ∀ a b c : Fin 4, a ≠ b → a ≠ c → b ≠ c →
    relabel a b c a = 0 ∧ relabel a b c b = 1 ∧ relabel a b c c = 2 := by
  decide

theorem no_proper_colouring_fix (n : Nat) (E : List (Nat × Nat)) (t0 t1 t2 : Nat)
    (h01 : (t0, t1) ∈ E ∨ (t1, t0) ∈ E) (h02 : (t0, t2) ∈ E ∨ (t2, t0) ∈ E) (h12 : (t1, t2) ∈ E ∨ (t2, t1) ∈ E)
    (h : (colourCNFfix n E t0 t1 t2).Unsat) :
    ∀ f : Nat → Fin 4, ∃ e ∈ E, f e.1 = f e.2 := by
  intro f
  apply Classical.byContradiction
  intro hc
  have hf : ∀ e ∈ E, f e.1 ≠ f e.2 := fun e he heq => hc ⟨e, he, heq⟩
  have ne : ∀ u v, ((u, v) ∈ E ∨ (v, u) ∈ E) → f u ≠ f v := by
    intro u v huv heq
    rcases huv with h1 | h1
    · exact hf _ h1 heq
    · exact hf _ h1 heq.symm
  have n01 := ne t0 t1 h01; have n02 := ne t0 t2 h02; have n12 := ne t1 t2 h12
  let g : Nat → Fin 4 := fun v => relabel (f t0) (f t1) (f t2) (f v)
  have hg : ∀ e ∈ E, g e.1 ≠ g e.2 := fun e he heq => hf e he (relabel_inj _ _ _ _ _ n01 n02 n12 heq)
  obtain ⟨g0, g1, g2⟩ := relabel_abc (f t0) (f t1) (f t2) n01 n02 n12
  have base := colouring_sat n E g hg
  have hu : ∀ v (c : Nat), c < 4 → (g v).val = c → (unitClause v c).eval (assign g) = true := by
    intro v c hc hv
    simp [unitClause, CNF.Clause.eval_add, CNF.Clause.eval_empty, assign_atom g v c hc, hv]
  have h2 := h (assign g)
  simp only [colourCNFfix, CNF.eval, List.all_toArray, List.all_append, Bool.and_eq_false_iff] at h2
  simp only [colourCNF, CNF.eval, List.all_toArray] at base
  rcases h2 with h2 | h2
  · rw [base] at h2; exact Bool.noConfusion h2
  · simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_false_iff] at h2
    have e0 := hu t0 0 (by omega) (by simp [g, g0])
    have e1 := hu t1 1 (by omega) (by simp [g, g1])
    have e2 := hu t2 2 (by omega) (by simp [g, g2])
    rcases h2 with h2 | h2 | h2 <;> simp_all

/-! ### Exact arithmetic in Q(√3, √5, √11), Shukla's coordinates

A point is 16 integers a: x = (Σ_m a[m] b_m)/96, y = (Σ_m a[8+m] b_m)/96, with b_m = √(3^m0 5^m1 11^m2) for the
bits m0 m1 m2 of m = 0..7, i.e. b = (1, √3, √5, √15, √11, √33, √55, √165). Since b_m b_n = coef m n · b_(m xor n),
the squared distance of two points is (Σ_k s_k b_k)/96² with the integers s computed by `sqNum`; the distance
is exactly 1 when s = (96², 0, ..., 0). -/

def coef (m n : Nat) : Int :=
  let k := m &&& n
  (if k &&& 1 ≠ 0 then 3 else 1) * (if k &&& 2 ≠ 0 then 5 else 1) * (if k &&& 4 ≠ 0 then 11 else 1)

def sqNum (d : Array Int) : Array Int :=
  (List.range 8).toArray.map fun k =>
    (List.range 8).foldl (fun acc m =>
      acc + coef m (m ^^^ k) * (d[m]! * d[m ^^^ k]! + d[8 + m]! * d[8 + (m ^^^ k)]!)) 0

def unitSq : Array Int := #[9216, 0, 0, 0, 0, 0, 0, 0]

def diff (p q : Array Int) : Array Int := (List.range 16).toArray.map fun i => p[i]! - q[i]!

end Plane
