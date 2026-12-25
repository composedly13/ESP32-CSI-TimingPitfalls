# Numbers of the paper, recomputed from the recordings

## Recordings
- recording A: 10 files, 3 nodes, 146,842 frames
- recording B: 113 files, 4 nodes, 2,706,086 frames
- frames whose largest amplitude is 1: 2,852,928 of 2,852,928

## Fill rate of the 10 ms grid (%), per file and node
- recording A, arrival: lowest node of a file 76.6 to 93.4, median file 81.2
- recording A, board: lowest node of a file 99.6 to 100.0, median file 100.0
- recording B, arrival: lowest node of a file 71.0 to 94.2, median file 78.2
- recording B, board: lowest node of a file 95.9 to 100.0, median file 100.0

## Clock steps
| recording | node | time (KST) | board clock (ms) | delay (ms) |
|---|---|---|---|---|
| A | 2 | 13:57:36 | -101 | +101 |
| B | 1 | 22:59:04 | +24 | -24 |
| B | 2 | 22:59:54 | +4 | -4 |
| B | 3 | 22:56:25 | +56 | -56 |
| B | 4 | 22:18:01 | +38 | -36 |
| B | 4 | 23:18:02 | +22 | -22 |

- odd board intervals 40, confirmed steps 6
- fill rate of the stepping node in its file: at least 99.83%
- frames left misaligned by one median per file: up to 42.3%
- minutes without a step before the first one: A node 2 4.7, B node 1 56.8, B node 2 57.7, B node 3 54.2, B node 4 15.8
- drift with the steps taken out (median, ppm): A node 1 -28.4, A node 2 -26.0, A node 3 -18.5, B node 1 17.2, B node 2 16.5, B node 3 25.4, B node 4 18.7
- files whose lowest node is below 99%: 5; stepped nodes in them: 2234 -, 2240 -, 2256 3, 2259 1 2, 2315 -

## One offset or one line, recording B: node pairs misaligned by 5 ms or more (% of 10 s windows)
| data | span (min) | median, offset | median, line | minimum, offset | minimum, line |
|---|---|---|---|---|---|
| as recorded | 1 | 0.8 | 1.1 | 4.4 | 1.2 |
| as recorded | 5 | 6.7 | 5.5 | 11.9 | 5.3 |
| as recorded | 30 | 59.1 | 36.5 | 64.7 | 34.3 |
| as recorded | 110 | 82.3 | 61.4 | 84.6 | 61.9 |
| steps corrected | 1 | 0.5 | 0.0 | 3.4 | 0.0 |
| steps corrected | 5 | 4.7 | 0.2 | 8.3 | 0.3 |
| steps corrected | 30 | 29.1 | 6.4 | 36.4 | 3.2 |
| steps corrected | 110 | 64.6 | 18.6 | 70.2 | 8.7 |

Each estimator is judged against its own 10 s values, so the columns do not rank the estimators.
`common_reference.csv` compares them against the same values.

## 1 s windows
| | A, arrival | A, board | B, arrival | B, board |
|---|---|---|---|---|
| missing slots, mean | 8.35 | 0.12 | 12.02 | 0.04 |
| windows with 20 or more missing (%) | 14.9 | 0.0 | 22.3 | 0.0 |
| last slot filled by all nodes (%) | 77.9 | 100.0 | 70.2 | 99.6 |
| correlation, empty slots set to zero | 0.112 | 0.002 | 0.306 | 0.001 |
| correlation, empty slots left out | 0.001 | 0.001 | -0.001 | -0.001 |

## Treatment of empty slots: mean correlation between nodes (share of windows with r >= 0.3)
| | A, arrival | A, board | B, arrival | B, board |
|---|---|---|---|---|
| zero | 0.112 (14.9%) | 0.002 (0.1%) | 0.306 (49.4%) | 0.001 (0.7%) |
| last value held | 0.000 (0.1%) | 0.002 (0.1%) | -0.001 (0.5%) | -0.001 (0.5%) |
| linear interpolation | -0.000 (0.2%) | 0.002 (0.1%) | -0.001 (0.6%) | -0.001 (0.5%) |
| left out | 0.001 (0.4%) | 0.001 (0.1%) | -0.001 (0.7%) | -0.001 (0.5%) |
| earlier pipeline | 0.117 (14.9%) |  | 0.313 (50.2%) |  |

## Other
- recording A, np.round: 3 of 30 file-node pairs below 60% filled, lowest 50.2%
- recording B, np.round: 2 of 452 file-node pairs below 60% filled, lowest 50.0%
- bursts of recording B: 8, 5.05 to 5.08 s, missing slots 58.9 against 11.7
- frames more than 20 ms late: 1.18% while a workbook was written, 0.48% at other times
- A node 1: 48,948 frames, repeated 11.5%, neighbours with r < 0.5 49.7%, further zeros 15.4%
- A node 2: 48,947 frames, repeated 2.5%, neighbours with r < 0.5 49.9%, further zeros 14.5%
- A node 3: 48,947 frames, repeated 6.0%, neighbours with r < 0.5 49.9%, further zeros 2.0%
- B node 1: 676,526 frames, repeated 30.1%, neighbours with r < 0.5 50.0%, further zeros 0.0%
- B node 2: 676,527 frames, repeated 32.1%, neighbours with r < 0.5 49.9%, further zeros 59.1%
- B node 3: 676,511 frames, repeated 32.8%, neighbours with r < 0.5 48.1%, further zeros 2.3%
- B node 4: 676,522 frames, repeated 23.8%, neighbours with r < 0.5 47.6%, further zeros 0.4%
