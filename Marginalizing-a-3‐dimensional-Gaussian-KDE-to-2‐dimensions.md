This page explains how to integrate (marginalize) a 3-dimensional Gaussian Kernel Density Estimate (KDE) over one variable to obtain a 2-dimensional KDE with a simple example
## Background and Equations
A Gaussian KDE is a weighted mixture of Gaussian kernels:
```math
f(x) \;=\; \frac{1}{n}\sum_{i=1}^n w_i \,\mathcal{N}(x \mid \mu_i, \Sigma_i),
```

where each kernel has mean $\mu_i \in \mathbb{R}^d$ and covariance matrix $\Sigma_i \in \mathbb{R}^{d\times d}$.

For a **3D KDE** ( $d=3$ ), write
```math
x = \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix},\qquad
\mu_i = \begin{pmatrix} \mu_{i,1} \\ \mu_{i,2} \\ \mu_{i,3} \end{pmatrix},\qquad
\Sigma_i =
\begin{pmatrix}
\Sigma_{i,11} & \Sigma_{i,12} & \Sigma_{i,13} \\
\Sigma_{i,21} & \Sigma_{i,22} & \Sigma_{i,23} \\
\Sigma_{i,31} & \Sigma_{i,32} & \Sigma_{i,33}
\end{pmatrix}.
```

To obtain the **2D marginal** over $(x_1,x_2)$, integrate out $x_3$:
```math
g(x_1,x_2) \;=\; \int_{-\infty}^{\infty} f(x_1,x_2,x_3)\,dx_3.
```

Because each kernel is Gaussian, the marginal of a single kernel is again Gaussian. Partition the mean and covariance as
```math
\mu_i = \begin{pmatrix} \mu_{i,y} \\ \mu_{i,z} \end{pmatrix},\qquad
\Sigma_i = \begin{pmatrix} \Sigma_{i,yy} & \Sigma_{i,yz} \\[4pt] \Sigma_{i,zy} & \Sigma_{i,zz} \end{pmatrix},
```

where $\mu_{i,y}\in\mathbb{R}^2$, $\mu_{i,z}\in\mathbb{R}$, $\Sigma_{i,yy}\in\mathbb{R}^{2\times2}$, and $\Sigma_{i,zz}\in\mathbb{R}$.

Then
```math
\int_{-\infty}^{\infty} \mathcal{N}(x \mid \mu_i,\Sigma_i)\,dx_3
\;=\;
\mathcal{N}\big( y \mid \mu_{i,y},\,\Sigma_{i,yy} \big),
\qquad y=(x_1,x_2).
```

Therefore the marginal KDE is
```math
g(y) \;=\; \frac{1}{n}\sum_{i=1}^n w_i \, \mathcal{N}\big(y \mid \mu_{i,y}, \Sigma_{i,yy}\big).
```

**Precision (inverse-covariance) form.** We store precision matrices $T_i=\Sigma_i^{-1}$ and partition them as
```math
T_i=\begin{pmatrix} T_{i,yy} & T_{i,yz} \\[3pt] T_{i,zy} & T_{i,zz} \end{pmatrix},
```

the marginal precision for $y$ is the Schur complement
```math
T_i^{(\text{marg})} \;=\; T_{i,yy} - T_{i,yz}\, T_{i,zz}^{-1}\, T_{i,zy}.
```

**Example**
Here is a script that can do this in python for  3D mock data

```python
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import multivariate_normal

# -----------------------------
# 1) Create synthetic 3D Gaussian mixture (like a 3D KDE)
# -----------------------------
np.random.seed(0)

n = 4  # number of kernels
mus = np.random.uniform(-2, 2, size=(n, 3))  # random means in 3D

# Create diagonal covariances with varying spread
Sigmas = np.zeros((n, 3, 3))
for i in range(n):
    scales = np.random.uniform(0.2, 0.5, size=3)  # bandwidths per dim
    Sigmas[i] = np.diag(scales**2)

weights = np.ones(n) / n  # equal weights

# -----------------------------
# 2) Define marginalization function (3D → 2D)
# -----------------------------
def marginal_kde_3d_to_2d(Y, mus, Sigmas, weights):
    """Compute the 2D marginal by integrating out the 3rd dimension."""
    m = Y.shape[0]
    vals = np.zeros(m)
    for i in range(len(mus)):
        mu_y = mus[i, :2]            # first two components
        Sigma_yy = Sigmas[i][:2, :2] # 2x2 block
        vals += weights[i] * multivariate_normal.pdf(Y, mean=mu_y, cov=Sigma_yy)
    return vals

# -----------------------------
# 3) Build grid and evaluate
# -----------------------------
x = np.linspace(-3, 3, 120)
y = np.linspace(-3, 3, 120)
xx, yy = np.meshgrid(x, y)
Y = np.column_stack([xx.ravel(), yy.ravel()])

# Evaluate the 2D marginal (analytically integrated over z)
Z_marginal = marginal_kde_3d_to_2d(Y, mus, Sigmas, weights).reshape(xx.shape)

# -----------------------------
# 4) For comparison: 3D KDE evaluated at z=0 slice
# -----------------------------
def kde_3d(XYZ, mus, Sigmas, weights):
    vals = np.zeros(XYZ.shape[0])
    for i in range(len(mus)):
        vals += weights[i] * multivariate_normal.pdf(XYZ, mean=mus[i], cov=Sigmas[i])
    return vals

zz0 = np.zeros_like(xx)
XYZ0 = np.column_stack([xx.ravel(), yy.ravel(), zz0.ravel()])
Z_slice = kde_3d(XYZ0, mus, Sigmas, weights).reshape(xx.shape)

# -----------------------------
# 5) Plot comparison
# -----------------------------
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
im0 = axs[0].imshow(Z_slice, extent=[x.min(), x.max(), y.min(), y.max()],
                    origin="lower", cmap="viridis")
axs[0].set_title("3D KDE slice at z=0")
plt.colorbar(im0, ax=axs[0])

im1 = axs[1].imshow(Z_marginal, extent=[x.min(), x.max(), y.min(), y.max()],
                    origin="lower", cmap="viridis")
axs[1].set_title("Analytic marginal over z")
plt.colorbar(im1, ax=axs[1])

for ax in axs:
    ax.set_xlabel("x")
    ax.set_ylabel("y")

plt.tight_layout()
plt.show()


