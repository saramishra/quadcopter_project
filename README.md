# Quadcopter hover recovery in MATLAB

This project compares position holding and attitude recovery after a quadcopter is displaced from hover. It models six degrees of freedom with twelve states and four inputs, then compares four controllers under the same simulated wind and noise samples.

## Why I chose this project

I'm Sara Mishra, a fourth-year Electrical and Electronics Engineering student interested in avionics. The math behind feedback is what drew me to control systems. I wanted to see what happens to a drone's ability to hold position when its controller has to estimate some of the states from noisy measurements.

## Run the study

Open this folder in MATLAB and run:

```matlab
[summary, trials] = run_hover_study;
```

Verified in MATLAB R2026b. The script uses base MATLAB functions. It runs three initial disturbance levels with 30 trials each, yielding 360 controller runs. A fixed random seed reproduces the trials. The script writes a trial table, a grouped summary, and a recovery plot to `results/`.

## Model and controllers

The model is linearized around level hover. The thrust input is a deviation from the 29.43 N hover thrust. Roll and pitch generate lateral acceleration, while the altitude channel responds to thrust. The simulation advances the model every 10 ms with an exact zero-order-hold discretization and clips each applied command to the stated bounds.

| Controller | Feedback used |
| --- | --- |
| Open loop | Constant hover thrust and zero torque |
| Cascaded PID + KF | A horizontal PD loop sets roll and pitch references. Attitude PD and altitude PID use estimated states. |
| Full-state LQR | True simulated states. This is the ideal-feedback reference. |
| LQG | The same LQR gain applied to states estimated by a discrete Kalman filter. |

The cascaded controller and LQG use the same estimator design and simulated measurements of position and attitude. Velocities and angular rates are inferred. Each controller in a trial receives the same wind and acceleration disturbance samples. The two estimated-feedback controllers also receive the same sensor noise samples, added to their respective trajectories.

## Read the outputs

- `summary.csv` reports mean horizontal and altitude RMSE, final horizontal error, attitude RMSE, the fraction of samples with clipped commands, and normalized control effort. It also reports the nearest-rank 95th percentile of trial-level horizontal RMSE.
- `trials.csv` contains the individual runs. Position-estimate RMSE is recorded for the two controllers that use an estimator.
- `moderate_recovery.png` shows the first moderate trial. The horizontal-error panel shows the three feedback controllers so their traces can be compared on the same scale.

The normalized effort metric integrates the squared command deviations after dividing each channel by its maximum absolute bound. It has units of seconds and serves as a relative measure of control activity. Attitude RMSE pools the roll, pitch and yaw samples.

## Results from the moderate scenario

| Controller | Mean horizontal RMSE (m) | Mean altitude RMSE (m) | Mean attitude RMSE (deg) |
| --- | ---: | ---: | ---: |
| Open loop | 55.268 | 1.121 | 9.238 |
| Cascaded PID + KF | 0.137 | 0.205 | 1.284 |
| Full-state LQR | 0.099 | 0.172 | 0.971 |
| LQG | 0.115 | 0.173 | 1.026 |

With the same estimated-feedback setup, LQG lowered mean horizontal RMSE by 16% relative to cascaded PID, while clipping its commands in 1.41% of samples versus 0.04% for cascaded PID. The full-state benchmark shows the performance obtained when exact state information is available.

![Moderate disturbance recovery plot](results/moderate_recovery.png)

## Scope

This is a simulation study of local hover recovery. Sensors are idealized as synchronous position and Euler-angle measurements with independent Gaussian noise. The model uses independent thrust and torque limits and omits motor mixing, actuator dynamics, and large-angle flight dynamics. Hardware validation is outside the scope.

[MathWorks reference on discrete Kalman estimation](https://www.mathworks.com/help/control/ref/ss.kalman.html)
