#!/usr/bin/env python
"""
intero2023_explore_e24.py -- EXPLORATORY E24 (Preregistration/deviations.md, 2026-12-10): variance partitioning
of breathing-run epoch BOLD (epoch type vs depth + rate), the breathing-run arm of LOC-T. Logged and committed
(df0c185) before any value was computed. The computation is shared with LOC-T (intero2023_loc_t.py): the E21
epoch set (E23 table) enters as data set "e21", and its rows go to Analysis/results/EXPLORATORY_E24_commonality.csv.
Share removed: Rscript Scripts/intero2023_loc_t_boot.R (writes EXPLORATORY_E24_share_removed.csv).

  python Scripts/intero2023_explore_e24.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import intero2023_loc_t as T

if __name__ == "__main__":
    T.tables()
    T.commonality()
