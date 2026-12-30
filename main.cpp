// Monte Carlo Option Pricing
// Author: Jin Kuang
// Calculate European call and put options using the Black-Scholes formula and Monte Carlo simulation
// The underlying stock pays no dividend

#include "OptionPricing.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using namespace chrono;
namespace fs = std::filesystem;

// plain vanilla option without dividend
constexpr double spot = 100, strike = 100, rate = 0.05;
constexpr int initialSeed = 2026, seedsNumber = 10, coverageSeed = 10000;
constexpr double z95 = 1.96;
constexpr array<int, 4> paths = {1000, 10000, 100000, 1000000};

struct Scenario
{
	double years, volatility;
};

const Scenario scenarios[] = {{1, 0.2}, {1, 0.4}, {2, 0.2}};

struct Method
{
	const char* name;
	decltype(&MonteCarloPricing) price;
};

const Method methods[] = {
	{"Standard", MonteCarloPricing},
	{"Antithetic", AntitheticMonteCarloPricing},
	{"Control variate", ControlVariateMonteCarloPricing}
};
constexpr int methodsNumber = static_cast<int>(size(methods));

struct Interval
{
	double lower, upper;
	bool covers(double benchmark) const { return lower <= benchmark && benchmark <= upper; }
};

// calculate the 95% confidence interval for the estimated option price
Interval ConfidenceInterval(double estimate, double se)
{
	return {estimate - z95 * se, estimate + z95 * se};
}

// calculate the Wilson confidence interval for the percentage of intervals that contain the Black-Scholes price
Interval WilsonInterval(int hits, int n)
{
	const double p = double(hits) / n, zz = z95 * z95;
	const double scale = 1.0 + zz / n;
	const double center = (p + zz / (2 * n)) / scale;
	const double half = z95 * sqrt((p * (1 - p) + zz / (4 * n)) / n) / scale;
	return {max(0.0, center - half), min(1.0, center + half)};
}

// calculate the slope of log(standard error) or log(RMSE) against log(number of paths)
double LogSlope(const array<double, paths.size()>& metric)
{
	double sx = 0, sy = 0, sxx = 0, sxy = 0;
	for (size_t i = 0; i < paths.size(); ++i)
	{
		if (!(metric[i] > 0))
			throw runtime_error("Log regression requires positive observations.");
		const double x = log(double(paths[i])), y = log(metric[i]);
		sx += x;
		sy += y;
		sxx += x * x;
		sxy += x * y;
	}
	const double n = double(paths.size());
	return (n * sxy - sx * sy) / (n * sxx - sx * sx);
}

// calculate the average price, pricing errors and estimated variance for each method
struct ComparisonStats
{
	double totalPrice = 0, totalAbsError = 0, totalSquaredError = 0;
	double totalSE = 0, totalVariance = 0;
	int hits = 0, n = 0;

	Interval add(double estimate, double se, double benchmark)
	{
		if (!isfinite(estimate) || !isfinite(se) || se < 0)
			throw runtime_error("Invalid simulation result.");
		const double error = estimate - benchmark;
		totalPrice += estimate;
		totalAbsError += abs(error);
		totalSquaredError += error * error;
		totalSE += se;
		totalVariance += se * se;
		const Interval ci = ConfidenceInterval(estimate, se);
		hits += ci.covers(benchmark);
		++n;
		return ci;
	}

	double mean() const { return totalPrice / n; }
	double mae() const { return totalAbsError / n; }
	double rmse() const { return sqrt(totalSquaredError / n); }
	double meanSE() const { return totalSE / n; }
	double variance() const { return totalVariance / n; }
	// calculate the standard error of the average price across all random seeds
	double seOfMean() const { return sqrt(totalVariance) / n; }
};

// calculate the median runtime for each method
double Median(vector<double> times)
{
	sort(times.begin(), times.end());
	return 0.5 * (times[(times.size() - 1) / 2] + times[times.size() / 2]);
}

ofstream Csv(const fs::path& folder, const char* name, const char* header)
{
	ofstream file;
	file.exceptions(ios::badbit | ios::failbit);
	file.open(folder / name);
	file << setprecision(17) << header << '\n';
	return file;
}

const char* sides[] = {"Call", "Put"};
const char* runHeader = "years,volatility,paths,method,seed,side,benchmark,estimate,se,ci_low,ci_high,covered";

// record the call and put prices for each random seed
void RecordPrices(ofstream& raw, Scenario s, int path, const char* method, int seed,
	const OptionPrice& price, const OptionPrice& MC, ComparisonStats stats[])
{
	for (int k = 0; k < 2; ++k)
	{
		const double exact = k == 0 ? price.call : price.put;
		const double estimate = k == 0 ? MC.call : MC.put;
		const double se = k == 0 ? MC.callSE : MC.putSE;
		const Interval ci = stats[k].add(estimate, se, exact);

		raw << s.years << ',' << s.volatility << ',' << path << ',' << method << ','
			<< seed << ',' << sides[k] << ',' << exact << ',' << estimate << ',' << se << ','
			<< ci.lower << ',' << ci.upper << ',' << ci.covers(exact) << '\n';
	}
}

struct MethodResults
{
	OptionPrice first{};
	ComparisonStats stats[2];
	vector<double> times;
	double medianTime = 0.0;
};

// measure the runtime separately from the pricing errors
void TimeMethods(Scenario s, int path, int seed, int repeats, MethodResults results[], ofstream& timing)
{
	for (int r = 0; r < repeats; ++r)
	{
		int order[methodsNumber]{};
		for (int position = 0; position < methodsNumber; ++position)
		{
			// change the order of the 3 methods for each run
			const int j = (position + seed - initialSeed + r) % methodsNumber;
			order[j] = position + 1;

			const auto start = steady_clock::now();
			const OptionPrice MC = methods[j].price(spot, strike, rate, s.volatility, s.years, path, seed);
			const auto finish = steady_clock::now();

			const duration<double, milli> time = finish - start;
			results[j].times.push_back(time.count());

			// use the first run for each random seed to calculate the average price
			OptionPrice& first = results[j].first;
			if (r == 0)
				first = MC;
			else if (MC.call != first.call || MC.put != first.put ||
				MC.callSE != first.callSE || MC.putSE != first.putSE)
				throw runtime_error("Inconsistent repeated seed.");
		}

		for (int j = 0; j < methodsNumber; ++j)
			timing << s.years << ',' << s.volatility << ',' << path << ',' << methods[j].name
				<< ',' << seed << ',' << r + 1 << ',' << order[j] << ',' << results[j].times.back() << '\n';
	}
}

struct Convergence
{
	array<double, paths.size()> seCurve{}, rmseCurve{};
};

// compare each method with standard Monte Carlo using the same number of paths
void PrintComparison(ofstream& report, Scenario s, int path, const char* method,
	const OptionPrice& price, const MethodResults& standard, const MethodResults& result)
{
	const double speedup = standard.medianTime / result.medianTime;
	const double runtimeReduction = 100.0 * (1.0 - 1.0 / speedup);

	for (int k = 0; k < 2; ++k)
	{
		const ComparisonStats& stats = result.stats[k];
		if (stats.variance() <= 0)
			throw runtime_error("Zero variance in benchmark grid.");

		const double exact = k == 0 ? price.call : price.put;
		const Interval ci = ConfidenceInterval(stats.mean(), stats.seOfMean());
		const double factor = standard.stats[k].variance() / stats.variance();
		const double reduction = 100.0 * (1.0 - 1.0 / factor);

		report << s.years << ',' << s.volatility << ',' << path << ',' << method << ','
			<< sides[k] << ',' << stats.n << ',' << exact << ',' << stats.mean() << ',' << stats.mae() << ','
			<< stats.rmse() << ',' << stats.meanSE() << ',' << stats.variance() << ',' << stats.seOfMean() << ','
			<< ci.lower << ',' << ci.upper << ',' << ci.covers(exact) << ',' << stats.hits << ','
			<< result.medianTime << ',' << reduction << ',' << factor << ',' << runtimeReduction << ','
			<< speedup << ',' << factor * speedup << '\n';

		if (path == paths.back())
			cout << setw(16) << method << " " << sides[k] << " " << stats.mean()
				<< "  95% CI [" << ci.lower << ", " << ci.upper << "]  RMSE " << stats.rmse()
				<< "  VR " << reduction << "%  median " << result.medianTime << " ms\n";
	}
}

// compare the accuracy and runtime of the 3 Monte Carlo methods for each number of paths
void RunPrices(const fs::path& folder, int repeats)
{
	auto raw = Csv(folder, "runs.csv", runHeader);
	auto timing = Csv(folder, "timing.csv", "years,volatility,paths,method,seed,repeat,position,ms");
	auto report = Csv(folder, "summary.csv",
		"years,volatility,paths,method,side,seeds,benchmark,mean_price,mae,rmse,mean_se,mean_variance,"
		"se_of_mean,ci_low,ci_high,covered,seed_hits,median_ms,variance_reduction_pct,vrf,"
		"runtime_reduction_pct,speedup,efficiency");
	auto convergence = Csv(folder, "convergence.csv", "years,volatility,method,side,se_slope,rmse_slope,target");

	for (auto s : scenarios)
	{
		const OptionPrice price = BlackScholes(spot, strike, rate, s.volatility, s.years);
		cout << "\nT = " << s.years << "   volatility = " << s.volatility << "   BS call / put = "
			<< price.call << " / " << price.put << '\n';

		Convergence curves[methodsNumber][2];
		for (size_t p = 0; p < paths.size(); ++p)
		{
			const int path = paths[p];
			MethodResults results[methodsNumber];

			// run each method once before measuring the runtime
			for (auto method : methods)
				method.price(spot, strike, rate, s.volatility, s.years, 1000, 7777);

			for (int seed = initialSeed; seed < initialSeed + seedsNumber; ++seed)
			{
				TimeMethods(s, path, seed, repeats, results, timing);
				for (int j = 0; j < methodsNumber; ++j)
					RecordPrices(raw, s, path, methods[j].name, seed, price, results[j].first, results[j].stats);
			}

			for (int j = 0; j < methodsNumber; ++j)
			{
				MethodResults& result = results[j];
				result.medianTime = Median(result.times);
				if (result.medianTime <= 0)
					throw runtime_error("Timer resolution too low.");

				PrintComparison(report, s, path, methods[j].name, price, results[0], result);
				for (int k = 0; k < 2; ++k)
				{
					curves[j][k].seCurve[p] = result.stats[k].meanSE();
					curves[j][k].rmseCurve[p] = result.stats[k].rmse();
				}
			}
		}

		for (int j = 0; j < methodsNumber; ++j)
		{
			for (int k = 0; k < 2; ++k)
			{
				const Convergence& curve = curves[j][k];
				convergence << s.years << ',' << s.volatility << ',' << methods[j].name << ',' << sides[k]
					<< ',' << LogSlope(curve.seCurve) << ',' << LogSlope(curve.rmseCurve) << ",-0.5\n";
			}
		}
	}
	raw.close();
	timing.close();
	report.close();
	convergence.close();
}

// check how often the 95% confidence interval contains the Black-Scholes price using a new set of random seeds
void RunCoverage(const fs::path& folder, int count)
{
	const int path = 10000;
	auto out = Csv(folder, "coverage.csv", "years,volatility,paths,method,side,seeds,hits,coverage,wilson_low,wilson_high,mean_width");
	auto raw = Csv(folder, "coverage_runs.csv", runHeader);
	for (auto s : scenarios)
	{
		const OptionPrice price = BlackScholes(spot, strike, rate, s.volatility, s.years);
		for (auto method : methods)
		{
			ComparisonStats stats[2];
			for (int i = 0; i < count; ++i)
			{
				const int seed = coverageSeed + i;
				const OptionPrice MC = method.price(spot, strike, rate, s.volatility, s.years, path, seed);
				RecordPrices(raw, s, path, method.name, seed, price, MC, stats);
			}
			for (int k = 0; k < 2; ++k)
			{
				const ComparisonStats& result = stats[k];
				const Interval w = WilsonInterval(result.hits, count);
				out << s.years << ',' << s.volatility << ',' << path << ',' << method.name << ',' << sides[k]
					<< ',' << count << ',' << result.hits << ',' << double(result.hits) / count << ',' << w.lower << ','
					<< w.upper << ',' << 2 * z95 * result.meanSE() << '\n';
			}
		}
	}
	raw.close();
	out.close();
}

// express vega per volatility point, theta per day and rho per 100 basis points
array<double, 5> Values(const BothGreeks& greeks, int k, bool convertUnits = true)
{
	const Greeks& g = k == 0 ? greeks.call : greeks.put;
	if (!convertUnits)
		return {g.delta, g.gamma, g.vega, g.theta, g.rho};
	return {g.delta, g.gamma, g.vega * 0.01, g.theta * (1.0 / 365.0), g.rho * 0.01};
}

// compare the estimated Greeks with the Greeks calculated using the Black-Scholes formula
void RunGreeks(const fs::path& folder, int path)
{
	const char* names[] = {"Delta", "Gamma", "Vega", "Theta", "Rho"};
	const char* units[] = {"per_dollar", "per_dollar_squared", "per_vol_point", "per_day", "per_100bp"};

	auto raw = Csv(folder, "greek_runs.csv", "years,volatility,paths,seed,side,greek,unit,estimate,se");
	auto out = Csv(folder, "greeks.csv",
		"years,volatility,paths_per_seed,seeds,side,greek,unit,analytical,bs_finite_difference,"
		"mc_mean,se_of_mean,ci_low,ci_high,bump_error,sampling_error,total_error");

	for (auto s : scenarios)
	{
		const auto exact = BlackScholesGreeks(spot, strike, rate, s.volatility, s.years);
		const auto fd = FiniteDifferenceBS(spot, strike, rate, s.volatility, s.years);
		const array<double, 5> targets[] = {Values(fd, 0), Values(fd, 1)};
		ComparisonStats stats[2][5];

		for (int seed = initialSeed; seed < initialSeed + seedsNumber; ++seed)
		{
			const GreekResult MC = MonteCarloGreeks(spot, strike, rate, s.volatility, s.years, path, seed);
			for (int k = 0; k < 2; ++k)
			{
				const auto estimate = Values(MC.estimate, k);
				const auto se = Values(MC.se, k);
				const auto& target = targets[k];
				for (int j = 0; j < 5; ++j)
				{
					stats[k][j].add(estimate[j], se[j], target[j]);
					raw << s.years << ',' << s.volatility << ',' << path << ',' << seed << ',' << sides[k]
						<< ',' << names[j] << ',' << units[j] << ',' << estimate[j] << ',' << se[j] << '\n';
				}
			}
		}
		for (int k = 0; k < 2; ++k)
		{
			const auto analytical = Values(exact, k);
			const auto& target = targets[k];
			for (int j = 0; j < 5; ++j)
			{
				const auto& result = stats[k][j];
				const double mean = result.mean();
				const auto ci = ConfidenceInterval(mean, result.seOfMean());
				out << s.years << ',' << s.volatility << ',' << path << ',' << result.n << ',' << sides[k]
					<< ',' << names[j] << ',' << units[j] << ',' << analytical[j] << ',' << target[j] << ',' << mean
					<< ',' << result.seOfMean() << ',' << ci.lower << ',' << ci.upper << ',' << target[j] - analytical[j]
					<< ',' << mean - target[j] << ',' << mean - analytical[j] << '\n';
				if (s.years == 2)
					cout << sides[k] << " " << names[j] << " (" << units[j] << ")  MC " << mean << "  BS " << analytical[j] << '\n';
			}
		}
	}
	raw.close();
	out.close();
}

void Check(bool ok, const char* description)
{
	if (!ok)
		throw runtime_error(description);
}

// check the option prices, standard errors and Greeks before running the simulation
void RunChecks()
{
	auto bs = BlackScholes(100, 100, .05, .2, 1);
	Check(abs(bs.call - 10.450583572185565) < 1e-10 && abs(bs.put - 5.573526022256971) < 1e-10, "BS reference");
	Check(abs(LogSlope({1, sqrt(.1), .1, sqrt(.001)}) + .5) < 1e-12, "Convergence regression");
	ComparisonStats sample;
	sample.add(9, 0.3, 10);
	sample.add(11, 0.4, 10);
	Check(abs(sample.seOfMean() - .25) < 1e-12 && sample.rmse() == 1, "SE aggregation or RMSE");
	const auto w = WilsonInterval(950, 1000);
	Check(w.lower > .934 && w.lower < .936 && w.upper > .961 && w.upper < .963, "Wilson interval");
	for (auto method : methods)
	{
		const auto expiry = method.price(90, 100, .05, .2, 0, 1000, 11);
		const auto flat = method.price(105, 100, 0, 0, 1, 1000, 11);
		Check(expiry.put == 10 && expiry.call == 0 && expiry.putSE == 0 && flat.call == 5 && flat.callSE == 0, "Boundary pricing");
		bool caught = false;
		try { method.price(100, 100, .05, .2, 1, 1, 11); }
		catch (const invalid_argument&) { caught = true; }
		Check(caught, "Invalid path count");
	}
	for (auto s : scenarios)
	{
		const OptionPrice price = BlackScholes(spot, strike, rate, s.volatility, s.years);
		// Check Put-call parity formula: P + S =  C + K * e^(-rT).
		const double parity = spot - strike * exp(-rate * s.years);
		Check(abs(price.call - price.put - parity) < 1e-10, "BS parity");
		for (auto m : methods)
		{
			const OptionPrice MC = m.price(spot, strike, rate, s.volatility, s.years, 100000, initialSeed);
			Check(MC.callSE > 0 && MC.putSE > 0 && abs(MC.call - price.call) < 7 * MC.callSE &&
				abs(MC.put - price.put) < 7 * MC.putSE, "Monte Carlo price or SE");
			if (m.price == ControlVariateMonteCarloPricing)
				Check(abs(MC.call - MC.put - parity) < 1e-8 && abs(MC.callSE - MC.putSE) < 1e-9, "Control parity or SE");
		}
		const auto exact = BlackScholesGreeks(spot, strike, rate, s.volatility, s.years);
		const auto fd = FiniteDifferenceBS(spot, strike, rate, s.volatility, s.years);
		const GreekResult MC = MonteCarloGreeks(spot, strike, rate, s.volatility, s.years, 100000, initialSeed);
		Check(abs(exact.call.delta - exact.put.delta - 1) < 1e-12 && abs(MC.estimate.call.gamma - MC.estimate.put.gamma) < 1e-10, "Greek parity");
		for (int k = 0; k < 2; ++k)
		{
			const auto analytical = Values(exact, k, false);
			const auto target = Values(fd, k, false);
			const auto estimate = Values(MC.estimate, k, false);
			const auto se = Values(MC.se, k, false);
			for (int j = 0; j < 5; ++j)
			{
				Check(abs(target[j] - analytical[j]) < .002 * abs(analytical[j]) + 1e-7, "BS finite difference");
				Check(se[j] > 0 && abs(estimate[j] - target[j]) < 7 * se[j], "Monte Carlo Greek or SE");
			}
		}
	}
	cout << "Pricing and sensitivity checks passed.\n";
}

// Prints the European call and put prices and the Greeks for plain vanilla options without dividend
int main(int argc, char* argv[])
{
	try
	{
		const string mode = argc > 1 ? argv[1] : "--full";
		if (argc > 2 || (mode != "--check" && mode != "--quick" && mode != "--full"))
		{
			cerr << "Usage: MonteCarloOptionPricing [--check | --quick | --full]\n";
			return 1;
		}
		RunChecks();
		if (mode == "--check")
			return 0;

		const bool full = mode == "--full";
		const fs::path folder = full ? "results" : "quick_results";
		fs::create_directories(folder);
		cout << fixed << setprecision(6) << "Pricing grid. Console shows 1M paths per seed.\n" << flush;
		RunPrices(folder, full ? 3 : 1);
		cout << "\nChecking 95% interval coverage on new seeds...\n" << flush;
		RunCoverage(folder, full ? 1000 : 100);
		cout << "\nGreeks for T=2 and volatility 20%. All cases are in greeks.csv.\n" << flush;
		RunGreeks(folder, full ? 1000000 : 100000);
		cout << "Saved eight CSV files in " << fs::absolute(folder).string() << '\n';
	}
	catch (const exception& error)
	{
		cerr << error.what() << '\n';
		return 1;
	}
}
