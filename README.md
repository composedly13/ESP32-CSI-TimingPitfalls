# ESP32-CSI-TimingPitfalls

[![tests](https://github.com/composedly13/ESP32-CSI-TimingPitfalls/actions/workflows/tests.yml/badge.svg)](https://github.com/composedly13/ESP32-CSI-TimingPitfalls/actions/workflows/tests.yml)
![python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25635325-blue)](https://doi.org/10.5281/zenodo.25635325)

Analysis code for the preprint

> Taeyoun Kim, "Silent SNTP Clock Steps and Spurious Inter-Node Correlation from Zero-Filled Gaps in Multi-Node ESP32
> Wi-Fi Channel State Information," Preprints.org, 2026. doi: [10.20944/preprints202612.2952.v1](https://doi.org/10.20944/preprints202612.2952.v1)

Video explanation (6 min, no background in Wi-Fi needed):

<a href="https://www.youtube.com/watch?v=t6y8Z1N7fPc"><img src="https://i.ytimg.com/vi/t6y8Z1N7fPc/maxresdefault.jpg" width="100%" alt="Video: Why Four Wi-Fi Sensors Agreed in an Empty Room"></a>

When several ESP32 boards send Wi-Fi channel state information (CSI) to one host, the frames of the boards have to be
placed on a common time grid. This repository examines two empty-room recordings and shows two problems:

- **Clock steps.** The clock of a board, set over the network (SNTP), jumped by 4 to 101 ms in the middle of a
  recording, at a different time on each board. The fill rate of the grid, our usual quality check, stayed at 99.8%
  or more for the board that jumped.
- **Zero-filled gaps.** Frames placed by their arrival time leave empty slots at the same moments on all boards. With
  zeros in these slots, the boards of an empty room appear correlated.

The recordings are on Hugging Face:
[TaeyounKim/ESP32-CSI-TimingPitfalls](https://huggingface.co/datasets/TaeyounKim/ESP32-CSI-TimingPitfalls)
(doi: [10.57967/hf/12806](https://doi.org/10.57967/hf/12806), CC BY 4.0).

![Clock steps](docs/clock_steps.png)

*Arrival minus board time of each node in recording B.* Dashed lines: detected steps of the board clock and their
sizes. Frames above 299 ms are not shown.

## Results

Correlation between nodes of the mean CSI amplitude in 1 s windows, empty room, mean over all windows and node pairs:

| Empty slots | A, arrival time | A, board clock | B, arrival time | B, board clock |
|---|---|---|---|---|
| **set to zero** | **0.112** | 0.002 | **0.306** | 0.001 |
| last value held | 0.000 | 0.002 | −0.001 | −0.001 |
| linear interpolation | 0.000 | 0.002 | −0.001 | −0.001 |
| left out | 0.001 | 0.001 | −0.001 | −0.001 |

Recording A: three nodes, 8 min, Raspberry Pi receiver. Recording B: four nodes, 113 min, laptop receiver. The two
recordings differ in date, number of nodes and layout, so they do not compare the receivers.

Clock steps found in the recordings (40 odd intervals of the board clock, of which 6 are steps):

| Recording | Node | Time (KST) | Board clock | Fill rate of the node in that file |
|---|---|---|---|---|
| A | 2 | 13:57:36 | −101 ms | 99.8% |
| B | 4 | 22:18:01 | +38 ms | 99.9% |
| B | 3 | 22:56:25 | +56 ms | 99.9% |
| B | 1 | 22:59:04 | +24 ms | 99.9% |
| B | 2 | 22:59:54 | +4 ms | 99.97% |
| B | 4 | 23:18:02 | +22 ms | 99.97% |

One median offset per one-minute file leaves up to 42.3% of a node's frames misaligned by the size of the step. There
is no independent record of the clock corrections, so the number of missed steps is not known, and steps smaller than
4 ms are outside the criterion. These numbers, and every other number of the paper that comes from the recordings, are
recomputed by

```bash
python scripts/run_all.py --data path/to/ESP32-CSI-TimingPitfalls/data --out results --figures figures
```

which writes `results/numbers.md` and one CSV per analysis.

## Check your own recording

```python
import numpy as np
from timingpitfalls import correct_steps, fill_rates, find_steps, read_file

d = read_file("data/A_rpi_20260916/csi_20260916_1357_normal_empty.csv")
g = d[d.node_id == 2]                                   # one node, in arrival order
delay = (g.rx_ms - g.board_ms).to_numpy(float)          # arrival minus board time, ms

steps, candidates, _ = find_steps(g.board_ms, delay)    # [(index, change of the board clock, change of the delay)]
delay = correct_steps(delay, steps)                     # steps taken out
t = g.rx_ms.to_numpy() - delay + np.median(delay)       # board clock, steps removed, on the host's time axis
print(steps, fill_rates(t, g.node_id.to_numpy())[0])
```

A step is an interval of the board clock that differs from 10 ms by 4 ms or more, together with a change of the median
delay by the same size in the opposite direction. The second condition separates steps from lost frames. For other
frame rates, change `PERIOD` in `timingpitfalls/clock.py`.

## Reproduce the paper

```bash
pip install -r requirements.txt
# download the dataset's data/ folder from Hugging Face, then:
python scripts/run_all.py --data path/to/ESP32-CSI-TimingPitfalls/data --out results --figures figures
```

The first run takes a few minutes, most of it for reading the Excel files, and keeps the frames in a `cache` folder of
about 0.8 GB. The CSV files in `results/` of this repository were written by this script.

| Topic | Code | Output in `results/` |
|---|---|---|
| Fill rate and delay of each file | `analysis.fill_by_file`, `delay_by_file` | `fill_by_file.csv`, `delay_by_file.csv` |
| Clock steps | `clock.find_steps`, `analysis.Clocks` | `clock_steps.csv`, `step_candidates.csv` |
| Interval between steps, drift | `analysis.sync_interval_bound`, `drift`, `step_interpretation` | `sync_interval_bound.csv`, `drift.csv`, `step_interpretation.csv` |
| Delay estimators | `analysis.estimator_stability`, `estimator_gap`, `common_reference` | `estimator_stability.csv`, `estimator_gap.csv`, `common_reference.csv` |
| One offset or one line | `analysis.offset_vs_line_pair`, `offset_vs_line_node` | `offset_vs_line_pair.csv`, `offset_vs_line_node.csv` |
| Empty slots and correlation | `analysis.Windows`, `gap_filling` | `windows_by_node.csv`, `windows_by_pair.csv`, `gap_filling.csv` |
| Rounding of the slot number | `analysis.rounding`, `low_fill_files` | `rounding.csv`, `low_fill_files.csv` |
| Late and bunched frames | `analysis.arrival_gaps`, `stalls`, `burst_events`, `late_groups`, `file_writes` | the CSV files of the same names |
| Content of the frames | `analysis.gap_filling`, `frames_by_node` | `peak_normalization.csv`, `frames_by_node.csv` |
| Single numbers of the text | `analysis.checks` | `checks.csv`, `numbers.md` |

| Figure | File in `figures/` |
|---|---|
| Arrival minus board time, recording B | `fig_steps_en_v1.png` |
| Correlation between nodes with and without zeros | `fig_zero_fill_corr_en_v1.png` |
| Fill rate of each file | `fig_fill_en_v1.png` |
| One offset or one line | `fig_const_vs_line_en_v1.png` |

`docs/clock_steps.png` is `fig_steps_en_v1.png`. The drawing uses Arial or Liberation Sans if installed; with another
font the spacing differs.

A few residuals lie exactly on the 5 ms limit of the columns `*_pct_ge5`. Rounding in the last binary digit can put
them on either side, so one or two 10 s windows (0.02 to 0.05 percentage points) can differ between computers.

## Layout

```
timingpitfalls/
  io.py        read the original CSV and Excel files; board time from the 32-bit column
  clock.py     slot numbers, fill rate, clock steps and their correction
  grid.py      frames on the grid, treatment of empty slots, windowed correlation
  analysis.py  the analyses, one function per table
scripts/       run_all.py, figures.py
tests/         unit tests on synthetic frames (python -m unittest discover -s tests -t .)
results/       the outputs of run_all.py
```

## Citation

Please cite the preprint above; `CITATION.cff` has the details. If you use the recordings, please also cite the
dataset.

```bibtex
@misc{kim2026timingpitfalls,
  author = {Kim, Taeyoun},
  title  = {Silent {SNTP} Clock Steps and Spurious Inter-Node Correlation from Zero-Filled Gaps in Multi-Node {ESP32} {Wi-Fi} Channel State Information},
  year   = {2026},
  publisher = {Preprints.org},
  note   = {Preprint},
  doi    = {10.20944/preprints202612.2952.v1}
}

@software{kim2026timingpitfallscode,
  author    = {Kim, Taeyoun},
  title     = {{ESP32-CSI-TimingPitfalls}: analysis code for clock steps and zero-filled gaps in multi-node {ESP32}
               {Wi-Fi} {CSI}},
  version   = {v1.0.0},
  year      = {2026},
  publisher = {Zenodo},
  url       = {https://github.com/composedly13/ESP32-CSI-TimingPitfalls},
  doi       = {10.5281/zenodo.25635325}
}

@misc{kim2026timingpitfallsdata,
  author    = {Kim, Taeyoun},
  title     = {{ESP32-CSI-TimingPitfalls}},
  year      = {2026},
  publisher = {Hugging Face},
  url       = {https://huggingface.co/datasets/TaeyounKim/ESP32-CSI-TimingPitfalls},
  doi       = {10.57967/hf/12806}
}
```

## License

The code is released under the MIT License (`LICENSE`). The dataset is released separately under CC BY 4.0.

---

## 한국어 요약

ESP32 보드 여러 대로 와이파이 채널 상태 정보(CSI)를 모을 때 생기는 시각 문제 두 가지의 분석 코드입니다. 하나는
인터넷 시각으로 맞추는 보드 시계가 기록 도중에 4~101 ms 튀는데도 채움률은 99.8% 이상으로 정상처럼 보이는
문제입니다. 다른 하나는 도착 시각으로 맞춘 뒤 빈 칸을 0으로 채우면 빈 방에서도 보드끼리 상관이 있는 것처럼 보이는
문제입니다. `scripts/run_all.py`에 데이터 폴더를 주면 논문의 표와 그림이 다시 나옵니다. 데이터는 허깅페이스
[TaeyounKim/ESP32-CSI-TimingPitfalls](https://huggingface.co/datasets/TaeyounKim/ESP32-CSI-TimingPitfalls)에
있습니다. 코드는 MIT 라이선스, 데이터는 CC BY 4.0입니다.
