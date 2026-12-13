# results/

- `HEADLINE.tsv` - 21 placements of 19 distinct graphs in the main table, with exact radius and centre of the open disk, number of points and
  of unit-distance edges, point file, stored 5-colouring. `tools/verify_all.py` reads it.
- `FRONTIER.tsv` - every graph certified in this work (radius, points, centre), including intermediate ones.
- `*_points.txt` - point files: one point per line, 16 integers (coordinates in Q(√3, √5, √11); see the main README).
- `*_cadical195.txt`, `*_kissat404.txt` - the certification logs of `tools/certify.py`, one per SAT solver: points,
  edges, strict disk membership, "4-colourable according to ...: False", and the checked 5-colouring.
- `colourings5/` - a proper 5-colouring of each headline graph: one colour (0-4) per point, in point-file order.
- `frontier.png` - the figure of the main README (`tools/plot_frontier.py`).
