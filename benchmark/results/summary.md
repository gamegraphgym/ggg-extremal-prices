Games solved of 10 per vertex count, with the median time to solve of the solved games; time limit 300 s.
A dash: not run, since no game of a smaller vertex count was solved.

| vertices | recursive (Zielonka) | original | paper_opt | extended |
|---:|---|---|---|---|
| 2 | 10 (28.5 µs) | 4 (32.9 s); 6 rejected | 10 (2.58 s) | 10 (530 µs) |
| 3 | 10 (29.5 µs) | 3 (293 s); 1 rejected | 8 (12 s); 2 rejected | 10 (1.22 ms) |
| 4 | 10 (43 µs) | 0 | 4 (84.5 s); 2 undecided | 8 (600 µs); 1 rejected, 1 undecided |
| 5 | 10 (42.5 µs) | - | 1 (184 s) | 10 (10.5 ms) |
| 6 | 10 (49 µs) | - | 0 | 6 (558 µs); 1 rejected, 1 undecided |
| 8 | 10 (53.5 µs) | - | - | 7 (923 µs) |
| 10 | 10 (66 µs) | - | - | 8 (1.99 ms) |
| 12 | 10 (77 µs) | - | - | 2 (3.15 ms); 2 rejected |
| 16 | 10 (94 µs) | - | - | 4 (554 ms); 2 rejected |
| 20 | 10 (94.5 µs) | - | - | 1 (701 µs); 3 rejected |
| 24 | 10 (144 µs) | - | - | 2 (62.6 s) |
| 32 | 10 (210 µs) | - | - | 2 (6.78 s) |

| solver | solved | timeout | rejected | undecided | wrong | failed | not run | solved without linear programs | linear programs' share of the solved games' time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| recursive (Zielonka) | 120 | 0 | 0 | 0 | 0 | 0 | 0 | n/a | n/a |
| original | 7 | 16 | 7 | 0 | 0 | 0 | 90 | 0 | 2% |
| paper_opt | 23 | 23 | 2 | 2 | 0 | 0 | 70 | 2 | 25% |
| extended | 70 | 39 | 9 | 2 | 0 | 0 | 0 | 49 | 60% |
