# Work and verification record

29 December 2026 UTC. OpenAI Codex (gpt-6.3-astra high) assisted with research, mathematical derivations, independent review, programming and writing. The [timestamped actions](actions.jsonl) are a partial record based on intermediate file times.

## Literature and scope

We searched the Physics Commons catalog and issues for random masses, chiral transport, random hopping, Dyson scaling and conductance. We checked related work on disordered wires, the two-parameter crossover and Brownian truncated variation. The sources are listed at the end of the [note](proof.md). In particular, we opened the publisher record and abstract for Xu and Chu, DOI 10.1088/1742-5468/aebe0b. The publisher indicates that full access requires a subscription or purchase. We did not find an open copy and did not read the full article. We make no claim about results beyond the abstract in that paper. Our argument is derived directly from the specified transfer system.

## Approach

1. We initially considered averaging across a short energy window to suppress resonances. At a single energy the terms of a fixed switch count already have the same sign. Opposite contributions require distinct counts with the same endpoints. Near-optimal switches must be widely spaced by a deletion argument. The possible first switch at time zero required an extra count in the spacing comparison.
2. An isolated switch between two competing paths supplies a block of opposite signs. We conditioned on the exterior of a fixed block only, then took a union bound. Conditioning on a previously selected maximizing path could bias the increments and would not give the required atom estimate.
3. This small probability still costs too much for the mean. Conditioning separately on all but an entrance segment exploits a column stretch and a determinant bound. The resulting second small factor works with no random variation of the prescribed energy. The remaining event reduces to a walk confined in reverse order.
4. The parity factor comes from the span-two local probabilities. We kept the grid alignment explicit because shifting the wall by a single level changes the comparison constant at the order under investigation. A killed walk occupation bound controls the possible loss inside the interval. It does not control resonances outside.
5. For typical log transmission, dynamic programming with a penalty for sign changes gives a reflected process with an endpoint term. We checked both Robin boundary signs in the exponential-time transform. The Brownian result does not by itself control the rare samples needed for the mean.
6. Independent readings checked the deletion argument, the left endpoint, conditioning, terminal parity, the transfer convention and the two probability factors. Finite tests included both real and complex transfer calculations on all 65,552 wires at the two tested lengths, 1,530 switching comparisons and 397 confined endpoint comparisons. The constants agreed with a calculation from the dual Gaussian. Twelve altered bounds were rejected. A clean copy reproduced the recorded output.

No finite calculation establishes the residual limit. The current upper estimate can still grow as a power of the logarithm.
