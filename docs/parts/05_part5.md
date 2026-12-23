# Part 5: Interpretation & Biological Insight

## Q10. Hypothesis evaluation

The hypothesis was that peak temperature, not cumulative thermal dose, sets the transcriptional response to a thermal excursion. The data support it, and the margin is not subtle.

The decisive comparison is between two exposures ranked in opposite orders on the two candidate quantities. Six hours at 40 °C delivers 18.0 degree-hours and changes 59 genes. One hour at 42.5 °C delivers 5.5 degree-hours, less than a third as much, and changes 241. A model in which response accumulates with exposure predicts the opposite ordering, so it is not merely unsupported but contradicted by the comparison it should have won.

Three further results make this mechanism rather than an artefact of threshold choice. Response size inverts when ranked by cumulative dose and never inverts when ranked by peak temperature, so no rescaling of the dose axis rescues the alternative. The two exposures differ in 246 genes head to head. And the conditions sharing a temperature correlate at Spearman 0.617, more tightly than either does with the higher-temperature condition at 0.331.

The enrichment pattern identifies the switch. Chaperone induction is present at every exposure and strengthens with peak temperature, the expected HSF1-threshold behaviour. Apoptotic regulation crosses significance only at 42.5 °C. So the graded part of the response is chaperone capacity and the discontinuous part is the decision to engage death signalling. For a manufacturing deviation that is the meaningful boundary, and it sits between 40 and 42.5 °C rather than between short and long.

The honest qualification is that duration was tested at only one temperature. These data refute cumulative dose at 40 °C; they do not exclude a dose effect nearer the threshold, where a longer hold might accumulate into a crossing. A 42.5 °C six-hour arm would settle it and is absent. The classifier qualifies the finding in the other direction: one hour at 40 °C is not reliably separable from an unheated control, so detectability is governed by peak temperature too.

## Q11. Actionable insights

The claim to validate is that the boundary between a recoverable and a consequential excursion is a peak temperature between 40 and 42.5 °C, and that crossing it engages apoptotic signalling rather than more chaperone expression.

The experiment is a threshold ladder in a production setting. Run an IgG-producing CHO line in parallel small-scale bioreactors at 37 °C control and one-hour peaks of 39, 40, 41, 42 and 43 °C, plus a matched 40 °C six-hour arm, sampling at the end of the excursion and 24 and 72 hours into recovery. Measure specific productivity by HPLC titer over integrated viable cell density; a targeted RT-qPCR panel of Dnajb1, Hsph1, Bag3 and Hspb1 plus the apoptotic genes that moved only at 42.5 °C; and product quality by size-exclusion and charge-variant chromatography at harvest.

The predictions are falsifiable. The threshold model predicts a step in apoptotic induction between 41 and 42 °C with chaperone induction rising smoothly across the whole ladder, and predicts the six-hour arm will sit with the mild exposures despite its much larger accumulated dose. A dose model predicts the six-hour arm sits with the severe ones instead. If apoptotic engagement and a product quality shift coincide at the same rung, that rung is the number a temperature specification should be written against.

## Q12. Limitations

The design limits generalisation three ways: one cell line, and a parental rather than producing one, so the manufacturing argument is mechanistic inference rather than demonstrated impact on titer; one harvest per condition with no recovery timepoint, so this is the acute response only; and duration tested at a single temperature, the gap noted above.

Four replicates per group is adequate but not generous and the classifier rests on 16 libraries. The accuracy is honest because feature selection ran inside each fold against a permuted-label null, but a leave-one-out estimate from 16 samples carries a wide interval and the pairwise task used 8. These are feasibility results, not a validated assay.

Ctrl_D1 is a clear outlier at robust z of -50.5. The sensitivity refit shows conclusions survive its removal, but its presence means the control group is less homogeneous than the heated groups and the baseline correspondingly less well estimated.

*Cricetulus griseus* annotation is incomplete and many gene models carry no symbol, so they cannot contribute to enrichment however strongly they move. The curated sets are small, frozen and human-derived, buying reproducibility at the cost of sensitivity, so a negative result means not detected by this test rather than absent. And transcript abundance is a proxy for cell state, so the inference that apoptotic signalling is engaged at 42.5 °C needs protein-level confirmation.
