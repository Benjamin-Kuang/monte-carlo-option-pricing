# Monte Carlo Option Pricing: Accuracy and Computational Cost

This C++ project compares Monte Carlo price estimates with Black-Scholes prices for European call and put options. It tests how many simulation paths are needed to keep the mean absolute pricing error below $0.05 for both options and measures how long each run takes. It also compares standard Monte Carlo with antithetic variates and control variates.

## Simulation and results

1,000, 10,000, 100,000, and 1,000,000 paths were tested across three scenarios, using the same ten random seeds (2026–2035) for each test. Each scenario used a $100 underlying stock price, a $100 strike price, a 5% risk-free rate, and no dividends.

The table shows the results for standard Monte Carlo at the 2 largest path counts. MAE is the mean absolute difference between the simulated price and the price calculated using the Black-Scholes formula across 10 runs. Standard error (SE) was calculated for each run and then averaged. Each run was timed 3 times, and the median of the 30 measurements was used for runtime.

| Maturity and volatility | Paths per run | MAE Call ($) | SE Call ($) | MAE Put ($) | SE Put ($) | Runtime (ms) |
|---|---:|---:|---:|---:|---:|---:|
| 1 year, 20% | 100,000 | 0.0395 | 0.0466 | 0.0243 | 0.0273 | 1.54 |
| 1 year, 20% | 1,000,000 | 0.0151 | 0.0147 | 0.0080 | 0.0087 | 15.44 |
| 1 year, 40% | 100,000 | 0.0772 | 0.0991 | 0.0482 | 0.0530 | 1.53 |
| 1 year, 40% | 1,000,000 | 0.0309 | 0.0313 | 0.0143 | 0.0168 | 15.42 |
| 2 years, 20% | 100,000 | 0.0598 | 0.0713 | 0.0303 | 0.0334 | 1.53 |
| 2 years, 20% | 1,000,000 | 0.0230 | 0.0225 | 0.0099 | 0.0106 | 15.40 |

For 1-year options at 20% volatility, 100,000 paths was the first count tested that met the $0.05 target for both options. In the other two scenarios, the put option still met the target at 100,000 paths, but the call option first met it at 1 million paths.

At 40% volatility, increasing the path count from 100,000 to 1 million reduced the MAE of the call option from $0.0772 to $0.0309, while the median runtime increased from 1.53 to 15.42 milliseconds.

## Variance reduction and runtime

With antithetic variates, each random draw was paired with its negative, and the two payoffs were averaged. With control variates, the terminal stock price was used as the control. The first 10% of the paths were used to estimate the coefficients, and the remaining 90% were used to calculate the option prices.

With either method, 100,000 paths was the first count tested that met the $0.05 target for both options in all three scenarios. For the 1-year call option at 40% volatility, the MAE at 100,000 paths decreased from $0.0772 to $0.0410 with antithetic variates and to $0.0227 with control variates.

The table compares the 3 methods for 2-year options at 20% volatility using 1 million paths per run. The estimated variance was calculated by averaging the squared standard errors across 10 runs.

| Method | Call variance reduction | Put variance reduction | Runtime (ms) |
|---|---:|---:|---:|
| Standard Monte Carlo | — | — | 15.40 |
| Antithetic variates | 50.55% | 39.04% | 9.48 |
| Control variates | 88.07% | 45.77% | 15.70 |

For the put option, control variates reduced the estimated variance by 45.77%, compared with 39.04% for antithetic variates. However, antithetic variates took 9.48 milliseconds per run, compared with 15.70 milliseconds for control variates. Across all 12 combinations of maturity, volatility, and path count, the product of estimated variance and runtime was lowest for calls with control variates and for puts with antithetic variates.

## Convergence and option Greeks

As the number of paths increased, the average SE decreased for all 3 methods. The slope of log(SE) against log(number of paths) ranged from −0.5044 to −0.5010, close to the expected value of −0.5.

At 10,000 paths, another 1,000 random seeds were tested for each scenario and method. The 95% confidence intervals included the Black-Scholes price in 92.8% to 95.2% of the runs.

Delta, Gamma, Vega, Theta, and Rho were estimated using central finite differences. The same random draws were used before and after changing each input. For 2-year call options at 20% volatility, the estimated Delta was 0.6900, compared with 0.6897 calculated using the Black-Scholes formula.

For comparison, the same input changes were used to calculate the Greeks from Black-Scholes prices. The 95% confidence intervals included 28 of these 30 estimates. The two exceptions were Gamma for the 1-year call and put options at 40% volatility.

## Run the project

Open `MonteCarloOptionPricing.slnx` in Visual Studio with C++17 or later, select Release and x64, and press Ctrl+F5. All three scenarios run automatically. Each full run replaces the 8 CSV files in the `results` folder.

[View the simulation results](results/summary.csv) | [View the option Greeks](results/greeks.csv)

[Read the one-page project summary](Report/Monte%20Carlo%20Option%20Pricing%20Summary.pdf)