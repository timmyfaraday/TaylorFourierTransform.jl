# Discrete Taylor Fourier Transform

The transform is available through two functions, which give the same result:
[`tft`](@ref), one harmonic at a time, and [`ftft`](@ref), all harmonics at once.

## Taylor-Fourier Transform
```@docs
tft
```

## Fast Taylor-Fourier Transform
```@docs
ftft
```

## DTFT Problem
```@docs
TaylorFourierTransform.AbstractDTFTProblem
```

```@docs
TaylorFourierTransform.DTFTProblem
```

```@docs
TaylorFourierTransform.build_problem
TaylorFourierTransform.samples_per_cycle
```

## DTFT Solution
```@docs
TaylorFourierTransform.AbstractDTFTSolution
```

```@docs
TaylorFourierTransform.DTFTSolution
```

## Estimators
```@docs
TaylorFourierTransform.sample_ospline
TaylorFourierTransform.center
TaylorFourierTransform.harmonic_estimator
TaylorFourierTransform.fast_estimator
```
