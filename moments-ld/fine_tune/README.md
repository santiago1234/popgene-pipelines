# Fine-Tune: Second Pass Optimization

This directory contains the second-stage optimization of demographic models,  
focused on refining parameter estimates to approach the global maximum likelihood.

## Optimization Protocol

1. **Launch multiple independent runs**  
   Run `N` independent optimization processes to explore the parameter space more thoroughly.

   - **Recommended method**: `fmin`  
   - **Perturbation**: `0.5 – 1.0` to introduce variation and escape local optima.

2. **Refine top-performing results**  
   Select the top-performing runs (e.g., top X% by likelihood) and re-optimize starting from their parameter estimates to further improve convergence.

   - **Recommended method**: `lbfgsb`  
   - **Perturbation**: `0.0` to fine-tune precisely from the selected starting points.

3. **Estimate confidence intervals**  
   Once the best-fitting model is identified, compute confidence intervals for its parameters to assess uncertainty.
