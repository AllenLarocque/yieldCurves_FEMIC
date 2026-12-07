# Test fixtures

`tsa40/` holds trimmed copies of the FEMIC model-input bundle of TSA 40:

- source: <https://github.com/UBC-FRESH/femic-tsa40-instance>, commit
  `d6c2f50e4a93e0f0a8f54898866f724325f11bc9`, files
  `data/model_input_bundle/{au_table,curve_table,curve_points_table}.csv`;
- trimmed to 10 of the 30 analysis units (`au_id` 4001000, 4002000, 4003000 = BWBS_AT L/M/H;
  4001001 = BWBS_SB L; 4001003, 4002003 = BWBS_SW L/M; 4002004 = ESSF_SW M; 4001007, 4002007,
  4003007 = BWBS_AT+SW L/M/H), with every row of `curve_table` and `curve_points_table` for
  their unmanaged and managed curves. Rows are otherwise unchanged (the leading unnamed
  row-index column included).

Licence: derived dataset by UBC FRESH Lab, Creative Commons Attribution 4.0 International
(CC BY 4.0, <https://creativecommons.org/licenses/by/4.0/>). Contains information licensed
under the Open Government Licence – British Columbia.
