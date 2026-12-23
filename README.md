# Master thesis
## Abstract
The accurate description of open quantum systems is a central challenge
in quantum physics, particularly in regimes where environmental effects
cannot be neglected.

While Markovian approximations often provide tractable models, many
realistic systems exhibit non-Markovian dynamics characterized by
memory effects. Capturing such dynamics requires theoretical and
numerical tools capable of handling long temporal correlations while
avoiding exponential computational costs.

The development of realistic quantum control protocols requires
explicitly accounting for environmental effects, which may significantly
alter the system dynamics and limit the performance of idealized control
strategies. Tensor network techniques provide an efficient framework to
address this challenge by mitigating the exponential growth of the Hilbert
space, enabling the simulation of open quantum systems beyond the
Markovian regime.

In particular, the OQuPy library implements state-of-the-art methods such
as the Time Evolving Matrix Product Operator (TEMPO) algorithm and
the process tensor formalism, allowing for numerically exact simulations
of non-Markovian dynamics. These tools make it possible to assess the
robustness of quantum control protocols in realistic settings where
system–environment interactions are non-negligible.

As an application, we investigate entanglement generation in a laser-
driven system of coupled quantum dots. The results demonstrate that
environmental effects can strongly impact the efficiency of control
protocols, highlighting the necessity of incorporating non-Markovian
dynamics in the design and validation of quantum technologies.
