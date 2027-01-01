# Preliminary common-length checking condition

The first graph checker omitted T_4,0 at t=106,107 from its expected
common-penalty condition. It stopped at N=155, s=62, t=106: the measured
read maximum was 5 while the baseline was 4. The finite location-profile
calculation independently found this third six-bit common penalty.

The condition in check.py was edited while the already launched Python
process still held the preceding code in memory. That process therefore
stopped on the old condition. The tables, encoder and cellwise classification
were not changed. The correct common-penalty locations are R_2,1,0;
T_4,0; T_6,0; and the inherited seven-bit X.

The initial stderr is transcribed from the tool result in
reproduction/graph_attempt01.stderr.log. No source snapshot was saved before
that first launch. check_attempt01_reconstructed.py reverses only the later
T_4,0 predicate insertion in the retained source; it is a reconstruction,
not an authenticated original source snapshot. The corrected second attempt
has an actual pre-launch source snapshot, check_attempt02.py.
