**Current code**

$$
\Sigma = - \frac{\varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} - \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2}}{S_{2}} + \frac{\varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} + \frac{\varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{S_{1}} + \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{S_{1}} - \frac{\varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}
$$

$$
\begin{aligned}
C^{JR1}_{R1} = C^{JR2}_{R1} = C^{JR3}_{R1} &= \frac{\frac{\varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} - \frac{\varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{JR1}_{R2} = C^{JR2}_{R2} = C^{JR3}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} + \frac{\varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{JR1}_{R3} = C^{JR2}_{R3} = C^{JR3}_{R3} &= \frac{- \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2}}{S_{2}} + \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma} \\
C^{S1}_{R1} &= \frac{- \frac{\varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{S1}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S3}}{S_{1}} + \frac{\varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{S1}_{R3} &= \frac{\frac{\varepsilon^{R1}_{S3}}{S_{1}}}{\Sigma} \\
C^{S2}_{R1} &= \frac{\frac{\varepsilon^{R3}_{S3}}{S_{2}}}{\Sigma} \\
C^{S2}_{R2} &= \frac{\frac{\varepsilon^{R1}_{S3}}{S_{2}} - \frac{\varepsilon^{R3}_{S3}}{S_{2}}}{\Sigma} \\
C^{S2}_{R3} &= \frac{- \frac{\varepsilon^{R1}_{S3}}{S_{2}}}{\Sigma} \\
C^{S3}_{R1} &= \frac{\frac{\varepsilon^{R2}_{S2}}{S_{2}} - \frac{\varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma} \\
C^{S3}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S2}}{S_{2}} + \frac{\varepsilon^{R1}_{S1}}{S_{1}}}{\Sigma} \\
C^{S3}_{R3} &= \frac{\frac{\varepsilon^{R1}_{S2}}{S_{2}} - \frac{\varepsilon^{R2}_{S2}}{S_{2}} - \frac{\varepsilon^{R1}_{S1}}{S_{1}} + \frac{\varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma} \\
\end{aligned}
$$

**Prototype (option A)**

$$
\Sigma = - S_{1} \varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3} - S_{1} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2} + S_{1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1} - S_{2} \varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}
$$

$$
\begin{aligned}
C^{JR1}_{R1} = C^{JR2}_{R1} = C^{JR3}_{R1} &= \frac{S_{1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3} - S_{2} \varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{JR1}_{R2} = C^{JR2}_{R2} = C^{JR3}_{R2} &= \frac{- S_{1} \varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{JR1}_{R3} = C^{JR2}_{R3} = C^{JR3}_{R3} &= \frac{- S_{1} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2} + S_{2} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{\Sigma} \\
C^{S1}_{R1} &= \frac{- S_{2} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S1}_{R2} &= \frac{- S_{2} \varepsilon^{R1}_{S3} + S_{2} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S1}_{R3} &= \frac{S_{2} \varepsilon^{R1}_{S3}}{\Sigma} \\
C^{S2}_{R1} &= \frac{S_{1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S2}_{R2} &= \frac{S_{1} \varepsilon^{R1}_{S3} - S_{1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S2}_{R3} &= \frac{- S_{1} \varepsilon^{R1}_{S3}}{\Sigma} \\
C^{S3}_{R1} &= \frac{S_{1} \varepsilon^{R2}_{S2} - S_{2} \varepsilon^{R2}_{S1}}{\Sigma} \\
C^{S3}_{R2} &= \frac{- S_{1} \varepsilon^{R1}_{S2} + S_{2} \varepsilon^{R1}_{S1}}{\Sigma} \\
C^{S3}_{R3} &= \frac{S_{1} \varepsilon^{R1}_{S2} - S_{1} \varepsilon^{R2}_{S2} - S_{2} \varepsilon^{R1}_{S1} + S_{2} \varepsilon^{R2}_{S1}}{\Sigma} \\
\end{aligned}
$$
