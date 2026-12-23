\clearpage
\pagenumbering{arabic}

# Part 1: Proposal & Scientific Question

## The research question

In CHO-K1 cells, is the transcriptional response to a thermal excursion set by the **peak temperature** reached or by the **cumulative thermal dose** absorbed, and can a classifier trained on expression alone recover the severity of an excursion a culture has experienced?

The question is narrow in three ways. The two candidate models make opposite predictions, so the result cannot be read either way after the fact. The readout is the transcriptome at a single harvest, not viability or titer. And the deliverable is defined: a severity classifier with an honest error rate.

The two competing models are separable because the design confounds them deliberately in opposite directions. Relative to 37 °C, exposure to 40 °C for six hours delivers 18.0 degree-hours of accumulated thermal dose at a peak of 40 °C. Exposure to 42.5 °C for one hour delivers only 5.5 degree-hours but reaches a peak of 42.5 °C. A cumulative-dose model predicts the larger response in the six-hour arm; a peak-temperature model predicts it in the one-hour arm. One of these is wrong, and the data decide which.

The hypothesis is that peak temperature dominates, because the canonical heat shock response is triggered by HSF1 trimerisation above a thermal threshold rather than by integrated exposure. The alternative, that sustained mild warming accumulates into an equivalent or larger response, is the assumption built into most process-deviation thinking, which treats time outside a temperature band as the quantity of interest.

## Q1. The "Why"

Temperature is the most tightly monitored parameter in a mammalian bioreactor, and excursions are among the most common manufacturing deviations. When one occurs the batch disposition question is immediate: was it consequential. The available tools are blunt. Viable cell density and titer lag by days, quality assays longer, and the decision is usually made against a specification written as time outside range, which is a cumulative-dose framing.

If the cell's actual response is governed by peak temperature instead, that specification is mismatched to the biology in a way that errs in both directions. A brief excursion to a high peak accrues little time outside range and can be closed out as minor even though it crosses the biological threshold, while a long drift at a mild temperature accrues a great deal of time and can trigger a full investigation even though the cells barely register it. Knowing which quantity the transcriptome tracks tells a process scientist which number to write the limit against.

Transcriptomics is also becoming cheap enough to use as a process analytical tool. A deviation investigation that can sample a bioreactor and ask what the cells experienced, rather than inferring it from the control chart, is a different capability from reading a temperature log.

## Q2. The Translation

The direct translation is batch disposition and specification setting. A severity classifier trained on expression is, in effect, a molecular witness to what a culture went through, and the useful output is not just a yes or no but a graded answer that separates a mild exposure from a severe one. Where the classifier confuses two conditions is as informative as where it succeeds, because it marks the point below which an excursion leaves no detectable transcriptional trace.

There is a product quality dimension as well. Heat shock, unfolded protein response and apoptotic signalling are the pathways that govern folding fidelity and secretory capacity, so an excursion that engages them plausibly affects aggregation, charge variants and host cell protein burden. Establishing which exposures engage those pathways identifies which deviations warrant quality testing rather than a paperwork closure.

Beyond manufacturing, the threshold-versus-accumulation distinction is a general question in cellular stress biology. Fever-range hyperthermia, ischaemic injury and therapeutic hyperthermia in oncology all involve tissue held above baseline for varying times, and whether damage tracks peak or integral determines how such exposures should be dosed and monitored.
