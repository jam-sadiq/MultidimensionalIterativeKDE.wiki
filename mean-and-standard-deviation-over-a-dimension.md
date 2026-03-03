# KDE-Based 2D Mean and Variance of Z

This page derives analytical formulas for the **conditional mean and variance of z** at each (x, y) location, given a 3D kernel density estimate.

---

## The Function

$$f(x, y, z) = \frac{h_x h_y h_z}{N (2\pi)^{3/2}} \sum_{i=1}^N \frac{1}{\lambda_i} \exp\left( -\frac{1}{2\lambda_i^2} \left[ h_x^2(x-X_i)^2 + h_y^2(y-Y_i)^2 + h_z^2(z-Z_i)^2 \right] \right)$$

where:
- $(X_i, Y_i, Z_i)$ are the sample points, $i = 1, \dots, N$
- $h_x, h_y, h_z$ are bandwidth scaling factors
- $\lambda_i$ is a per-point adaptive bandwidth

---

## Goal

For each fixed $(x, y)$, treat $f(x, y, z)$ as an unnormalized 1D distribution in $z$
and compute its **mean** and **variance**. The result is a **2D map** — one value per $(x, y)$ pixel.

---

## Derivation

### Step 1: Factor out the z-independent weight

For fixed $(x, y)$, define the **xy-weight** of each component:

$$\tilde{w}_i(x,y) = \frac{1}{\lambda_i} \exp\left( -\frac{h_x^2(x-X_i)^2 + h_y^2(y-Y_i)^2}{2\lambda_i^2} \right)$$

The function separates as:

$$f(x,y,z) = C \sum_{i=1}^N \tilde{w}_i(x,y) \cdot \exp\left( -\frac{h_z^2(z - Z_i)^2}{2\lambda_i^2} \right)$$

Each z-term is a Gaussian with centre $Z_i$ and width $\sigma_i = \lambda_i / h_z$.

### Step 2: Integrate over z

$$\int_{-\infty}^{\infty} \exp\left(-\frac{h_z^2(z-Z_i)^2}{2\lambda_i^2}\right) dz = \frac{\lambda_i \sqrt{2\pi}}{h_z}$$

### Step 3: Normalized mixture weights

The $1/\lambda_i$ in $\tilde{w}_i$ and the $\lambda_i$ from the z-integral cancel, giving:

$$\boxed{ \pi_i(x,y) = \frac{\exp\!\left(-\dfrac{h_x^2(x-X_i)^2 + h_y^2(y-Y_i)^2}{2\lambda_i^2}\right)}{\displaystyle\sum_j \exp\!\left(-\dfrac{h_x^2(x-X_j)^2 + h_y^2(y-Y_j)^2}{2\lambda_j^2}\right)} }$$

---
which is same as marginalized 2D KDE 
## Results

### Mean

$$\boxed{ \mu_z(x,y) = \sum_{i=1}^N \pi_i(x,y)  Z_i }$$

### Variance

By the law of total variance for mixtures:

$$\boxed{ \sigma^2_z(x,y) = \underbrace{\sum_{i} \pi_i(x,y)\left(Z_i - \mu_z\right)^2}_{\text{between-component}} + \underbrace{\sum_{i} \pi_i(x,y) \frac{\lambda_i^2}{h_z^2}}_{\text{within-component}} }$$

### Standard deviation

$$\sigma_z(x,y) = \sqrt{\sigma^2_z(x,y)}$$




 $\pi_i(x,y)$  Influence of point $i$ at location $(x,y)$ |


## Notes

- The prefactor $\frac{h_x h_y h_z}{N(2\pi)^{3/2}}$ cancels in $\pi_i$ and does not affect mean or variance.
- Larger $\lambda_i$ increases a point's xy reach **and** its within-component z-uncertainty.