"""PyMC model definitions.

Intended contents:
- hierarchical power law with intrinsic scatter:
  ln(M_i) ~ N(alpha + gamma * ln(R_i), sigma^2), latent true M_i and R_i,
  Gaussian measurement likelihoods in linear mass and radius
- the same model without intrinsic scatter, for comparison
"""
