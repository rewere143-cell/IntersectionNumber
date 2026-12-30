# Edge Clique Covers of Graphs of Given Order and Size

**Zhijun Lu, Chengshuo Qiao and Qirui Ying**

[Paper](IntersectionNumber.pdf) · [LaTeX source](IntersectionNumber.tex)

Given a graph, how many cliques are needed to cover all its edges? The paper determines the largest possible minimum for graphs with a prescribed number of vertices and edges and studies the cases of equality.

## Computations

The programs use the Python standard library. Run them with Python 3.10 or later and assertions enabled.

| Program | Purpose |
| --- | --- |
| [CheckIntersection.py](CheckIntersection.py) | Construct clique covers and check that they cover every edge. |
| [verify_intersection_independent.py](verify_intersection_independent.py) | Compute minimum covers for small graphs by exact set cover. |
| [verify_intersection_equality.py](verify_intersection_equality.py) | Test the equality cases on small graphs. |

The finite checks complement the proofs in the paper. The bibliography is included in the source. To rebuild the paper, run pdfLaTeX twice on the source file.
