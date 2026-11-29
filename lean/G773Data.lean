/-! Shukla's G773 (arXiv:2611.06269): 773 points (16 integers each, tools/udg.py format) and its 3817 unit edges, in
the order used for the CNF runs/lean/g773_fix.cnf. Both are read from text files embedded in this source. -/

def parseInts (line : String) : Array Int :=
  ((line.splitOn " ").filter (· ≠ "")).toArray.map String.toInt!

def g773pts : Array (Array Int) :=
  ((include_str "g773/points.txt").splitOn "\n").filter (· ≠ "") |>.toArray.map parseInts

def g773edges : List (Nat × Nat) :=
  ((include_str "g773/edges.txt").splitOn "\n").filter (· ≠ "") |>.map fun l =>
    let a := parseInts l
    (a[0]!.toNat, a[1]!.toNat)
