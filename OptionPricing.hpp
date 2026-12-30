#pragma once
// OptionPricing.hpp
// Declare the OptionPricing Struct, the Black-Scholes formula, and Monte Carlo pricing functions
// Author: Jin Kuang

struct OptionPrice
{
	double call;
	double put;
	double callSE = 0.0;
	double putSE = 0.0;
};

// calculate call price and put price for the European options using Black-Scholes formula
OptionPrice BlackScholes(double spot, double strike, double rate, double volatility, double years);

// estimate European call and put prices using Monte Carlo simulation with the given number of paths and random seed
OptionPrice MonteCarloPricing(double spot, double strike, double rate, double volatility, double years, int paths, int seed);

// estimate European call and put prices using antithetic variates
OptionPrice AntitheticMonteCarloPricing(double spot, double strike, double rate, double volatility, double years, int paths, int seed);

// use the terminal stock price as a control variate
OptionPrice ControlVariateMonteCarloPricing(double spot, double strike, double rate,
	double volatility, double years, int paths, int seed);

// express vega and rho per unit change in volatility and interest rate and theta per year
struct Greeks
{
	double delta, gamma, vega, theta, rho;
};

struct BothGreeks
{
	Greeks call, put;
};

struct GreekResult
{
	BothGreeks estimate, se;
};

// calculate the Greeks for European call and put options using the Black-Scholes formula
BothGreeks BlackScholesGreeks(double spot, double strike, double rate, double volatility, double years);

// calculate the Greeks using finite differences of the Black-Scholes prices
BothGreeks FiniteDifferenceBS(double spot, double strike, double rate, double volatility, double years);

// estimate the Greeks using Monte Carlo simulation and finite differences
GreekResult MonteCarloGreeks(double spot, double strike, double rate, double volatility, double years,
	int paths, int seed);
