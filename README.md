# Sensor Fusion Techniques

# Second order spring and damper system with dynamics

## We represent derivatives with the symbol $ "\dot ."$

# Variable names
1. x - position
2. v - velocity (x')
3. a - acceleration (x'')
4. b - damping constant 
5. k - spring constant

# Equations are represented by
## For the spring
$$F(t) = -kx(t) $$

## For the damper
$$F(t) = b\dot x(t) $$

## Force based Movement of the block
$$F(t) = m\ddot x(t) $$

### The continuous‑time dynamics of a mass–spring–damper with external force F(t) are:
$$m\ddot {x}+b\dot {x}+kx=F(t) $$

### Measurement sensor available is position:
$$\ddot {x}= F(t) -\frac{b}{m} \dot {x}-\frac{k}{m}x$$

### At transient
$$ \ddot x(t) = f(t, \dot x(t),  x(t)) $$


## Standard form of Continuous State Space Representation
$$ \dot x(t) = Ax(t) + Bu(t)$$
$$ y(t) = Cx(t) + Du(t)$$

 ### Rewriting in state space form

$\begin{bmatrix} \ddot x \\\\ \dot x \end{bmatrix}$ = $\begin{bmatrix} -b/m & k/m \\\\ 1 & 0 \end{bmatrix}$  $\begin{bmatrix} \dot x \\\\ x \end{bmatrix} + \begin{bmatrix} 1/m \\\\ 0 \end{bmatrix} F$  

$x $ = $\begin{bmatrix} 0 & 1 \end{bmatrix}$  $\begin{bmatrix} \dot x \\\\ x \end{bmatrix} + \begin{bmatrix} 0 \end{bmatrix} F$ 





### Measurement sensor available is an accelerometer and position proximity: