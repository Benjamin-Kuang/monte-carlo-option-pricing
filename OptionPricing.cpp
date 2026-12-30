// OptionPricing.cpp
// Implement the OptionPricing Struct, the Black-Scholes formula, and Monte Carlo pricing functions
// Author: Jin Kuang

#include "OptionPricing.hpp"
#include <cmath>
#include <algorithm>
#include <random>
#include <stdexcept>
#include <array>

using namespace std;

namespace
{
	void CheckInputs(double spot, double strike, double rate, double volatility, double years)
	{
		if (spot <= 0 || strike <= 0 || volatility < 0 || years < 0 ||
		    !isfinite(spot) || !isfinite(strike) || !isfinite(rate) ||
		    !isfinite(volatility) || !isfinite(years))
			throw invalid_argument("Check the stock price, strike, rate, volatility and maturity.");
	}
}

// return the probability of a standard normal variable less than x
double normalCDF(double x)
{
	return 0.5 * erfc(-x / sqrt(2.0));
}

// calculate call price and put price for the European options using Black-Scholes formula
OptionPrice BlackScholes(double spot, double strike, double rate, double volatility, double years)
{
	CheckInputs(spot, strike, rate, volatility, years);
	const double volatilityPeriod = sqrt(years) * volatility;
	const double discountedStrike = strike * exp(-rate * years);

	if (volatilityPeriod == 0.0)
		return { max(spot - discountedStrike, 0.0), max(discountedStrike - spot, 0.0) };

	const double d1 = (log(spot / strike) + (rate + 0.5 * volatility * volatility) * years) / volatilityPeriod;
	const double d2 = d1 - volatilityPeriod;

	OptionPrice price;
	price.call = spot * normalCDF(d1) - discountedStrike * normalCDF(d2);
	price.put = discountedStrike * normalCDF(-d2) - spot * normalCDF(-d1);

	return price;
}

// calculate the standard error of average discounted payoff
double StandardError(double sum, double sumSquares, int paths, double discount)
{
	if (paths < 2)
		throw invalid_argument("Standard error requires two independent observations.");
	const double variance = (sumSquares - sum * (sum / paths)) / (paths - 1);
	return sqrt(max(variance, 0.0) / paths) * discount;
}

// calculate the average discounted payoff and standard error for all 3 methods
struct PayoffSums
{
	double callSum = 0.0, putSum = 0.0;
	double callSumSquares = 0.0, putSumSquares = 0.0;

	void add(double call, double put)
	{
		callSum += call;
		putSum += put;
		callSumSquares += call * call;
		putSumSquares += put * put;
	}

	OptionPrice price(int observations, double discount) const
	{
		OptionPrice result;
		result.call = (callSum / observations) * discount;
		result.put = (putSum / observations) * discount;
		result.callSE = StandardError(callSum, callSumSquares, observations, discount);
		result.putSE = StandardError(putSum, putSumSquares, observations, discount);
		return result;
	}
};

// estimate European call and put prices using Monte Carlo simulation with the given number of paths and random seed
OptionPrice MonteCarloPricing(double spot, double strike, double rate, double volatility, double years, int paths, int seed)
{
	if (paths < 2)
		throw invalid_argument("Use at least two paths.");

	CheckInputs(spot, strike, rate, volatility, years);
	if (volatility == 0.0 || years == 0.0)
		return BlackScholes(spot, strike, rate, volatility, years);

	mt19937 generator(seed);
	normal_distribution<double> normal(0.0, 1.0);

	const double drift = (rate - 0.5 * volatility * volatility) * years;
	const double volatilityPeriod = volatility * sqrt(years);
	const double discount = exp(-rate * years);

	PayoffSums sums;

	for (int i = 0; i < paths; ++i)
	{
		const double z = normal(generator);
		const double finalSpot = spot * exp(drift + volatilityPeriod * z);

		sums.add(max(finalSpot - strike, 0.0), max(strike - finalSpot, 0.0));
	}

	return sums.price(paths, discount);
}

// estimate European call and put prices using antithetic variates
OptionPrice AntitheticMonteCarloPricing(double spot, double strike, double rate, double volatility, double years, int paths, int seed)
{
	if (paths < 4 || paths % 2 != 0)
	{
		throw invalid_argument("Use an even path count of at least four.");
	}

	CheckInputs(spot, strike, rate, volatility, years);
	if (volatility == 0.0 || years == 0.0)
		return BlackScholes(spot, strike, rate, volatility, years);

	const int pairs = paths / 2;
	const double volatilityPeriod = volatility * sqrt(years);
	const double discount = exp(-rate * years);

	mt19937 generator(seed);
	normal_distribution<double> normal(0.0, 1.0);

	const double drift = (rate - 0.5 * volatility * volatility) * years;

	PayoffSums sums;

	for (int i = 0; i < pairs; ++i)
	{
		const double z = normal(generator);

		const double finalSpotPlus = spot * exp(drift + volatilityPeriod * z);
		const double finalSpotMinus = spot * exp(drift - volatilityPeriod * z);

		// calculate each payoff before averaging the pair
		const double callPair = 0.5 * (max(finalSpotPlus - strike, 0.0) + max(finalSpotMinus - strike, 0.0));

		const double putPair = 0.5 * (max(strike - finalSpotPlus, 0.0) + max(strike - finalSpotMinus, 0.0));

		sums.add(callPair, putPair);
	}

	return sums.price(pairs, discount);
}

// use the terminal stock price as a control variate
OptionPrice ControlVariateMonteCarloPricing(double spot, double strike, double rate,
	double volatility, double years, int paths, int seed)
{
	if (paths < 4)
		throw invalid_argument("Use at least 4 paths.");

	CheckInputs(spot, strike, rate, volatility, years);
	if (volatility == 0.0 || years == 0.0)
		return BlackScholes(spot, strike, rate, volatility, years);

	const int pilotPaths = max(2, paths / 10);
	const int pricingPaths = paths - pilotPaths;
	const double drift = (rate - 0.5 * volatility * volatility) * years;
	const double volatilityPeriod = volatility * sqrt(years);
	const double discount = exp(-rate * years);
	const double expectedSpot = spot / discount;

	mt19937 generator(seed);
	normal_distribution<double> normal(0.0, 1.0);

	// estimate betaCall and betaPut using the pilot paths
	double sumX = 0.0, sumXX = 0.0;
	double sumCall = 0.0, sumPut = 0.0;
	double sumXCall = 0.0, sumXPut = 0.0;

	for (int i = 0; i < pilotPaths; ++i)
	{
		const double z = normal(generator);
		const double finalSpot = spot * exp(drift + volatilityPeriod * z);
		const double x = finalSpot - expectedSpot;
		const double call = max(finalSpot - strike, 0.0);
		const double put = max(strike - finalSpot, 0.0);

		sumX += x;
		sumXX += x * x;
		sumCall += call;
		sumPut += put;
		sumXCall += x * call;
		sumXPut += x * put;
	}

	const double denominator = sumXX - sumX * sumX / pilotPaths;
	double betaCall = 0.0, betaPut = 0.0;

	if (denominator > 0.0)
	{
		betaCall = (sumXCall - sumX * sumCall / pilotPaths) / denominator;
		betaPut = (sumXPut - sumX * sumPut / pilotPaths) / denominator;
	}

	// use the remaining paths to estimate the call price and put price
	PayoffSums sums;

	for (int i = 0; i < pricingPaths; ++i)
	{
		const double z = normal(generator);
		const double finalSpot = spot * exp(drift + volatilityPeriod * z);
		const double x = finalSpot - expectedSpot;
		const double call = max(finalSpot - strike, 0.0) - betaCall * x;
		const double put = max(strike - finalSpot, 0.0) - betaPut * x;

		sums.add(call, put);
	}

	return sums.price(pricingPaths, discount);
}

// calculate the Greeks for European call and put options using the Black-Scholes formula
BothGreeks BlackScholesGreeks(double spot, double strike, double rate, double volatility, double years)
{
	CheckInputs(spot, strike, rate, volatility, years);
	if (volatility == 0.0 || years == 0.0)
		throw invalid_argument("Greeks require positive volatility and maturity.");
	const double root = sqrt(years);
	const double scale = volatility * root;
	const double d1 = (log(spot / strike) + (rate + 0.5 * volatility * volatility) * years) / scale;
	const double d2 = d1 - scale;
	const double density = exp(-0.5 * d1 * d1) / sqrt(2.0 * acos(-1.0));
	const double discountedStrike = strike * exp(-rate * years);
	const double gamma = density / (spot * scale);
	const double vega = spot * density * root;
	const double decay = -spot * density * volatility / (2.0 * root);

	BothGreeks result;
	result.call.delta = normalCDF(d1);
	result.put.delta = -normalCDF(-d1);
	result.call.gamma = result.put.gamma = gamma;
	result.call.vega = result.put.vega = vega;
	result.call.theta = decay - rate * discountedStrike * normalCDF(d2);
	result.put.theta = decay + rate * discountedStrike * normalCDF(-d2);
	result.call.rho = years * discountedStrike * normalCDF(d2);
	result.put.rho = -years * discountedStrike * normalCDF(-d2);
	return result;
}

namespace
{
	enum Leg { Base, SpotUp, SpotDown, VolUp, VolDown, TimeUp, TimeDown, RateUp, RateDown, Count };

	struct Terms
	{
		double spot, rate, volatility, years;
		double discountedStrike, volatilityPeriod, drift;
	};

	// increase and decrease the spot price, volatility, time to maturity and risk-free rate separately
	struct Bumps
	{
		double ds, dv = 0.001, dt = 1.0 / 365.0, dr = 0.0001;
		array<Terms, Count> legs{};

		Bumps(double spot, double strike, double rate, double volatility, double years)
		{
			CheckInputs(spot, strike, rate, volatility, years);
			if (volatility <= dv || years <= dt)
				throw invalid_argument("Volatility and maturity must exceed their central bumps.");

			ds = 0.01 * spot;
			legs.fill({spot, rate, volatility, years, 0, 0, 0});
			legs[SpotUp].spot += ds;
			legs[SpotDown].spot -= ds;
			legs[VolUp].volatility += dv;
			legs[VolDown].volatility -= dv;
			legs[TimeUp].years += dt;
			legs[TimeDown].years -= dt;
			legs[RateUp].rate += dr;
			legs[RateDown].rate -= dr;

			for (auto& x : legs)
			{
				x.discountedStrike = strike * exp(-x.rate * x.years);
				x.volatilityPeriod = x.volatility * sqrt(x.years);
				x.drift = -0.5 * x.volatility * x.volatility * x.years;
			}
		}

		Greeks differences(const array<double, Count>& value) const
		{
			Greeks result;
			result.delta = (value[SpotUp] - value[SpotDown]) / (2 * ds);
			result.gamma = (value[SpotUp] - 2 * value[Base] + value[SpotDown]) / (ds * ds);
			result.vega = (value[VolUp] - value[VolDown]) / (2 * dv);
			// time to maturity decreases as time passes
			result.theta = (value[TimeDown] - value[TimeUp]) / (2 * dt);
			result.rho = (value[RateUp] - value[RateDown]) / (2 * dr);
			return result;
		}
	};

	// update the average and sum of squared deviations for each Greek after each path
	struct Moments
	{
		double mean = 0.0, m2 = 0.0;
		void add(double x, int n)
		{
			const double difference = x - mean;
			mean += difference / n;
			m2 += difference * (x - mean);
		}
		double se(int n) const { return sqrt(max(0.0, m2) / (n - 1) / n); }
	};
	struct GreekMoments
	{
		Moments delta, gamma, vega, theta, rho;
		void add(const Greeks& g, int n)
		{
			delta.add(g.delta, n);
			gamma.add(g.gamma, n);
			vega.add(g.vega, n);
			theta.add(g.theta, n);
			rho.add(g.rho, n);
		}
		Greeks means() const { return {delta.mean, gamma.mean, vega.mean, theta.mean, rho.mean}; }
		Greeks errors(int n) const { return {delta.se(n), gamma.se(n), vega.se(n), theta.se(n), rho.se(n)}; }
	};
}

// calculate the Greeks using finite differences of the Black-Scholes prices
BothGreeks FiniteDifferenceBS(double spot, double strike, double rate, double volatility, double years)
{
	const Bumps bumps(spot, strike, rate, volatility, years);
	array<double, Count> call{}, put{};
	for (size_t i = 0; i < Count; ++i)
	{
		const Terms& x = bumps.legs[i];
		const auto price = BlackScholes(x.spot, strike, x.rate, x.volatility, x.years);
		call[i] = price.call;
		put[i] = price.put;
	}
	return {bumps.differences(call), bumps.differences(put)};
}

// estimate the Greeks using Monte Carlo simulation and finite differences
GreekResult MonteCarloGreeks(double spot, double strike, double rate, double volatility, double years,
	int paths, int seed)
{
	if (paths < 2)
		throw invalid_argument("Greeks require at least two paths.");
	const Bumps bumps(spot, strike, rate, volatility, years);
	mt19937 generator(seed);
	normal_distribution<double> normal(0.0, 1.0);
	GreekMoments calls, puts;

	// use the same standard normal variable for all 9 option prices on each path
	for (int i = 0; i < paths; ++i)
	{
		const double z = normal(generator);
		array<double, Count> call{}, put{};
		for (size_t j = 0; j < Count; ++j)
		{
			const Terms& x = bumps.legs[j];
			// calculate the difference between the discounted stock price and the discounted strike price
			const double diff = x.spot * exp(x.drift + x.volatilityPeriod * z) - x.discountedStrike;
			call[j] = max(diff, 0.0);
			put[j] = max(-diff, 0.0);
		}
		calls.add(bumps.differences(call), i + 1);
		puts.add(bumps.differences(put), i + 1);
	}
	GreekResult result;
	result.estimate = {calls.means(), puts.means()};
	result.se = {calls.errors(paths), puts.errors(paths)};
	return result;
}
