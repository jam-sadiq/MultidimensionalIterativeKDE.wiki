This page explains how to integrate (marginalize) a 3-dimensional Gaussian Kernel Density Estimate (KDE) over one variable to obtain a 2-dimensional KDE with a simple example
## Background and Equations

A Gaussian KDE is a weighted mixture of Gaussian kernels:

$f(x) \;=\; \frac{1}{n}\sum_{i=1}^n w_i \,\mathcal{N}(x \mid \mu_i, \Sigma_i),$

where each kernel has mean $(\mu_i \in \mathbb{R}^d\)$ and covariance matrix $(\Sigma_i \in \mathbb{R}^{d\times d})$.

For a **3D KDE** ( $d=3$ ), write
$ x = \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix},\qquad
\mu_i = \begin{pmatrix} \mu_{i,1} \\ \mu_{i,2} \\ \mu_{i,3} \end{pmatrix},\qquad
\Sigma_i =
\begin{pmatrix}
\Sigma_{i,11} & \Sigma_{i,12} & \Sigma_{i,13} \\
\Sigma_{i,21} & \Sigma_{i,22} & \Sigma_{i,23} \\
\Sigma_{i,31} & \Sigma_{i,32} & \Sigma_{i,33}
\end{pmatrix}.$

To obtain the **2D marginal** over \((x_1,x_2)\), integrate out \(x_3\):

\[
g(x_1,x_2) \;=\; \int_{-\infty}^{\infty} f(x_1,x_2,x_3)\,dx_3.
\]

Because each kernel is Gaussian, the marginal of a single kernel is again Gaussian. Partition the mean and covariance as
\[
\mu_i = \begin{pmatrix} \mu_{i,y} \\ \mu_{i,z} \end{pmatrix},\qquad
\Sigma_i = \begin{pmatrix} \Sigma_{i,yy} & \Sigma_{i,yz} \\[4pt] \Sigma_{i,zy} & \Sigma_{i,zz} \end{pmatrix},
\]
where \(\mu_{i,y}\in\mathbb{R}^2\), \(\mu_{i,z}\in\mathbb{R}\), \(\Sigma_{i,yy}\in\mathbb{R}^{2\times2}\), and \(\Sigma_{i,zz}\in\mathbb{R}\).

Then
\[
\int_{-\infty}^{\infty} \mathcal{N}(x \mid \mu_i,\Sigma_i)\,dx_3
\;=\;
\mathcal{N}\big( y \mid \mu_{i,y},\,\Sigma_{i,yy} \big),
\qquad y=(x_1,x_2).
\]

Therefore the marginal KDE is
\[
g(y) \;=\; \frac{1}{n}\sum_{i=1}^n w_i \, \mathcal{N}\big(y \mid \mu_{i,y}, \Sigma_{i,yy}\big).
\]

**Precision (inverse-covariance) form.** If you store precision matrices \(T_i=\Sigma_i^{-1}\) and partition them as
\[
T_i=\begin{pmatrix} T_{i,yy} & T_{i,yz} \\[3pt] T_{i,zy} & T_{i,zz} \end{pmatrix},
\]
the marginal precision for \(y\) is the Schur complement
\[
T_i^{(\text{marg})} \;=\; T_{i,yy} - T_{i,yz}\, T_{i,zz}^{-1}\, T_{i,zy}.
\]

**Notes**
- If \(\Sigma_i\) is diagonal (per-dimension bandwidths), simply take the first two diagonal entries squared as \(\Sigma_{i,yy}\).
- If you only have a 3D grid of evaluated densities, the
A Gaussian KDE is a weighted mixture of Gaussian kernels:

f(x)  =  1n∑i=1nwi N(x∣μi,Σi),f(x) \;=\; \frac{1}{n}\sum_{i=1}^n w_i \,\mathcal{N}(x \mid \mu_i, \Sigma_i),f(x)=n1​i=1∑n​wi​N(x∣μi​,Σi​),
where each kernel has mean μi∈Rd\mu_i \in \mathbb{R}^d
μi​∈Rd and covariance matrix Σi∈Rd×d\Sigma_i \in \mathbb{R}^{d\times d}
Σi​∈Rd×d.

For a 3D KDE ( d=3d=3
d=3 ), write

x=(x1x2x3),μi=(μi,1μi,2μi,3),Σi=(Σi,11Σi,12Σi,13Σi,21Σi,22Σi,23Σi,31Σi,32Σi,33).x = \begin{pmatrix} x_1 \\ x_2 \\ x_3 \end{pmatrix},\qquad
\mu_i = \begin{pmatrix} \mu_{i,1} \\ \mu_{i,2} \\ \mu_{i,3} \end{pmatrix},\qquad
\Sigma_i =
\begin{pmatrix}
\Sigma_{i,11} & \Sigma_{i,12} & \Sigma_{i,13} \\
\Sigma_{i,21} & \Sigma_{i,22} & \Sigma_{i,23} \\
\Sigma_{i,31} & \Sigma_{i,32} & \Sigma_{i,33}
\end{pmatrix}.x=