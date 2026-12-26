# Selected AI activity for PC-90809

This is a timestamped work record from the quantum-problem subtask. It summarizes selected actions from the session and omits private workspace details and unrelated work. It is not a complete session export. All times are UTC on 2026-12-26. OpenAI Codex used gpt-6.3-astra at high reasoning effort.

| Time | Activity |
| --- | --- |
| 12:17:13 | Started the quantum track and checked the pending-reply queue. |
| 12:17:23–12:17:54 | Downloaded the official problem and contribution datasets, selected currently open quantum entries and searched the Commons issues for existing contributions. |
| 12:18–12:19 | Selected PC-90809. Read #6426 and #6854, including their pinned proof files and open cases. |
| 12:19–12:26 | Investigated the proposed trace inequality from #6426 for contractive witnesses. The entrywise truncation of a rank-one weight matrix does not give a general contractive Schur multiplier. A comparison involving two complementary groups of indices also failed to close the estimate. This direction produced no claimed result. |
| 12:28:30 | Returned to the output-phase inequalities in #6854, focusing on how the rank of the projector enters its loss term. |
| 12:29:35–12:29:52 | Tested a single-vector loss for the three-input case. SciPy's constrained search suggested a coefficient near 0.057. A grid restricted to the simpler parameter choice $\kappa=1$ suggested a uniform 0.0574. The grid only directed the search. |
| 12:30:35 | Recorded the general projection argument. Order the last-row weights and use the upper compression to control the sum of the $N$ smallest weights. Only $k-N$ vectors require the phase estimate. |
| 12:31:43 | Used SymPy to expand the rational parameter bound, then checked the quartic with a quadratic lower estimate at $3/25$. |
| 12:32:44 | Wrote the proof through the parameter estimates. |
| 12:33:48 | Compared the current solution form with the local example. |
| 12:34:15 | The first parameter test applied $25Y\ge36t$ up to $1/3$. It failed beyond the stated interval $[0,3/11]$. Corrected the test domain and kept the erroneous extension as a negative control. |
| 12:34:50 | Added independent matrix tests, including filtered Choi maps, qubit outputs, and equality examples. The rational and spectral tests passed. |
| 12:36:03 | Added the separate per-vector interpolation argument, giving (8), (9) and the sufficient condition for the exact inequality. Rechecked both formulas numerically. |
| 12:36:39–12:36:46 | Built the PDF with the available AMS fonts, inspected the text and checked for further PC-90809 submissions. |
| 12:37:11–12:37:53 | Read the named results from the three arXiv papers listed in the log and rebuilt the three-page proof. |
