#include "Particle.h"
#include "CxReactionSampler.h"
#include "DBoundarySource.h"
#include "TargetIncident.h"

#include <limits>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>

namespace
{
	constexpr double HighEnergyCxFateBalanceRelativeTolerance = 1.e-10;
	constexpr int CxSamplingSourceStride = 1000;
	constexpr double CxDirectionPi = 3.14159265358979323846;

	int cxSignedUnitBin(double value, int bin_count)
	{
		if (!std::isfinite(value) || bin_count <= 0)
			return -1;
		const double normalized =
			0.5 * (std::clamp(value, -1., 1.) + 1.);
		return std::min(
			bin_count - 1,
			static_cast<int>(normalized * bin_count));
	}

	int cxUnitBin(double value, int bin_count)
	{
		if (!std::isfinite(value) || bin_count <= 0)
			return -1;
		const double normalized = std::clamp(value, 0., 1.);
		return std::min(
			bin_count - 1,
			static_cast<int>(normalized * bin_count));
	}

	int cxPoloidalAngleBin(double angle_rad, int bin_count)
	{
		if (!std::isfinite(angle_rad) || bin_count <= 0)
			return -1;
		double wrapped = angle_rad;
		while (wrapped < -CxDirectionPi)
			wrapped += 2. * CxDirectionPi;
		while (wrapped >= CxDirectionPi)
			wrapped -= 2. * CxDirectionPi;
		return std::min(
			bin_count - 1,
			static_cast<int>(
				(wrapped + CxDirectionPi) /
				(2. * CxDirectionPi) * bin_count));
	}

	std::vector<double> cxBirthEnergyEdgesEV()
	{
		const double threshold = MCHighEnergyThresholdEV;
		if (!std::isfinite(threshold) || threshold <= 0.)
			throw std::runtime_error(
				"MCHighEnergyThresholdEV must be positive for CX fate bins");
		std::vector<double> edges{
			0., 20., 50., 100., 150., 300., 500., 1000., 2000.,
			5000., std::numeric_limits<double>::infinity()};
		const auto insertion =
			std::lower_bound(edges.begin(), edges.end(), threshold);
		if (insertion == edges.end() || *insertion != threshold)
			edges.insert(insertion, threshold);
		return edges;
	}

	int cxBirthEnergyBin(double energy_eV)
	{
		if (!std::isfinite(energy_eV) || energy_eV < 0.)
			throw std::runtime_error("Invalid post-CX birth energy");
		const std::vector<double> edges = cxBirthEnergyEdgesEV();
		const auto upper =
			std::upper_bound(edges.begin(), edges.end(), energy_eV);
		const auto index = static_cast<int>(
			std::distance(edges.begin(), upper)) - 1;
		return std::clamp(index, 0, static_cast<int>(edges.size()) - 2);
	}

	struct HighEnergyCxFateBalance
	{
		double resolved_weight{0.};
		double unresolved_weight{0.};
		double accounted_weight{0.};
		double balance_error{0.};
	};

	template <typename Weights>
	HighEnergyCxFateBalance calculateHighEnergyCxFateBalance(
		double created_weight, const Weights &weights,
		const std::string &context)
	{
		if (!std::isfinite(created_weight) || created_weight < 0.)
			throw std::runtime_error(
				"Invalid high-energy CX created weight for " + context);

		HighEnergyCxFateBalance balance;
		for (const double weight : weights)
		{
			if (!std::isfinite(weight) || weight < 0.)
				throw std::runtime_error(
					"Invalid high-energy CX first-fate weight for " +
					context);
			balance.resolved_weight += weight;
		}

		const double tolerance =
			HighEnergyCxFateBalanceRelativeTolerance *
			std::max(
				{1., std::abs(created_weight),
				 std::abs(balance.resolved_weight)});
		if (!K_WeightWindow && balance.resolved_weight > created_weight + tolerance)
			throw std::runtime_error(
				"High-energy CX first-fate weight exceeds created weight for " +
				context);

		const double residual = created_weight - balance.resolved_weight;
		balance.unresolved_weight =
			residual > tolerance ? residual : 0.;
		balance.accounted_weight =
			balance.resolved_weight + balance.unresolved_weight;
		balance.balance_error =
			created_weight - balance.accounted_weight;
		return balance;
	}

	double isotropicPolarAngle()
	{
		return std::acos(std::clamp(2.0 * Tools::Random() - 1.0, -1.0, 1.0));
	}

	double diagnosticSegmentLength(
		const double *position, const double *next_position,
		const double *velocity, double trace_time)
	{
		const double speed = std::sqrt(
			Tools::sqr(velocity[0]) +
			Tools::sqr(velocity[1]) +
			Tools::sqr(velocity[2]));
		if (std::isfinite(speed) && std::isfinite(trace_time) &&
			trace_time > 0.)
			return speed * trace_time;
		return std::sqrt(
			Tools::sqr(next_position[0] - position[0]) +
			Tools::sqr(next_position[1] - position[1]) +
			Tools::sqr(next_position[2] - position[2]));
	}

	double isotopeMassScale(int isotope)
	{
		if (isotope == 2)
			return 0.5 * EireneHeavyEnergyScale;
		if (isotope == 3)
			return EireneHeavyEnergyScale / 3.0;
		return 1.0;
	}

	double densitySourceMassScale(EireneDensitySource source)
	{
		switch (source)
		{
		case EireneDensitySource::DIon:
		case EireneDensitySource::DNeutralTri:
		case EireneDensitySource::D2NeutralTri:
			return isotopeMassScale(2);
		case EireneDensitySource::TIon:
		case EireneDensitySource::TNeutralTri:
		case EireneDensitySource::T2NeutralTri:
			return isotopeMassScale(3);
		default:
			return 1.0;
		}
	}

	std::array<double, 3> sampleThermalVelocity(double temperature_eV,
											 double particle_mass,
											 const std::vector<double> &flow)
	{
		const double theta = 2.0 * pi * Tools::Random();
		const double phi = isotropicPolarAngle();
		double speed = 0.0;
		if (K_Maxwell == 1)
			speed = Tools::Maxwell(temperature_eV, particle_mass);
		else if (K_Maxwell == 2)
			speed = std::sqrt(3.0 * qe * temperature_eV / particle_mass);

		std::array<double, 3> velocity{
			speed * std::sin(phi) * std::cos(theta),
			speed * std::sin(phi) * std::sin(theta),
			speed * std::cos(phi)};
		for (int component = 0; component < 3 && component < static_cast<int>(flow.size()); ++component)
			velocity[component] += flow[component];
		return velocity;
	}

	void samplePointInTriangle(int tri_index, double &r, double &z)
	{
		const auto &tri = Grid4.tris_[tri_index];
		double u = Tools::Random();
		double v = Tools::Random();
		if (u + v > 1.0)
		{
			u = 1.0 - u;
			v = 1.0 - v;
		}
		const auto &a = Grid4.nodes_[tri.v[0]];
		const auto &b = Grid4.nodes_[tri.v[1]];
		const auto &c = Grid4.nodes_[tri.v[2]];
		r = a.r + u * (b.r - a.r) + v * (c.r - a.r);
		z = a.z + u * (b.z - a.z) + v * (c.z - a.z);
	}

	double triangleStepLimit(int tri_index, double speed, double requested_dt)
	{
		if (tri_index < 0 || static_cast<std::size_t>(tri_index) >= Grid4.tris_.size() || speed <= 0.)
			return requested_dt;
		const auto &tri = Grid4.tris_[tri_index];
		double min_edge = std::numeric_limits<double>::max();
		for (int edge = 0; edge < 3; ++edge)
		{
			const auto &a = Grid4.nodes_[tri.v[edge]];
			const auto &b = Grid4.nodes_[tri.v[(edge + 1) % 3]];
			const double length = std::hypot(a.r - b.r, a.z - b.z);
			if (length > 0.)
				min_edge = std::min(min_edge, length);
		}
		if (!std::isfinite(min_edge) || min_edge == std::numeric_limits<double>::max())
			return requested_dt;
		return std::min(requested_dt, 0.25 * min_edge / speed);
	}

	int findTriangleContainingPoint(double x, double y)
	{
		for (std::size_t tri = 0; tri < Grid4.tris_.size(); ++tri)
			if (Grid4.Ifingrid(static_cast<int>(tri), x, y))
				return static_cast<int>(tri);
		return -1;
	}

	int findTriangleAlongRay(double x, double y, const std::vector<double> &velocity)
	{
		const double speed_rz = std::hypot(velocity[0], velocity[1]);
		if (speed_rz <= 1.e-20)
			return -1;
		const double ux = velocity[0] / speed_rz;
		const double uy = velocity[1] / speed_rz;
		const double offsets[] = {1.e-9, 1.e-8, 1.e-7, 1.e-6, 1.e-5, 1.e-4, 1.e-3, 1.e-2, 1.e-1};
		for (double offset : offsets)
		{
			const int tri = findTriangleContainingPoint(x + ux * offset, y + uy * offset);
			if (tri >= 0)
				return tri;
		}
		return -1;
	}

	bool placePointInsideTriangleAlongVelocity(int tri_index, double &x, double &y,
										   const std::vector<double> &velocity)
	{
		if (tri_index < 0 || static_cast<std::size_t>(tri_index) >= Grid4.tris_.size())
			return false;
		const double speed_rz = std::hypot(velocity[0], velocity[1]);
		if (speed_rz <= 1.e-20)
			return false;
		const double ux = velocity[0] / speed_rz;
		const double uy = velocity[1] / speed_rz;
		for (double offset : {1.e-9, 1.e-8, 1.e-7, 1.e-6, 1.e-5})
		{
			const double x_try = x + ux * offset;
			const double y_try = y + uy * offset;
			if (Grid4.Ifingrid(tri_index, x_try, y_try))
			{
				x = x_try;
				y = y_try;
				return true;
			}
		}
		return false;
	}

	bool nudgePointInsideTriangle(int tri_index, double &x, double &y)
	{
		if (tri_index < 0 || static_cast<std::size_t>(tri_index) >= Grid4.tris_.size())
			return false;
		const bool already_inside = Grid4.Ifingrid(tri_index, x, y);

		const auto &tri = Grid4.tris_[tri_index];
		const double cx = (Grid4.nodes_[tri.v[0]].r + Grid4.nodes_[tri.v[1]].r + Grid4.nodes_[tri.v[2]].r) / 3.0;
		const double cy = (Grid4.nodes_[tri.v[0]].z + Grid4.nodes_[tri.v[1]].z + Grid4.nodes_[tri.v[2]].z) / 3.0;
		const double dx = cx - x;
		const double dy = cy - y;
		const double distance = std::hypot(dx, dy);
		if (distance <= 1.e-20)
			return false;

		double min_edge = std::numeric_limits<double>::max();
		for (int edge = 0; edge < 3; ++edge)
		{
			const auto &a = Grid4.nodes_[tri.v[edge]];
			const auto &b = Grid4.nodes_[tri.v[(edge + 1) % 3]];
			const double length = std::hypot(a.r - b.r, a.z - b.z);
			if (length > 0.)
				min_edge = std::min(min_edge, length);
		}
		if (!std::isfinite(min_edge) || min_edge == std::numeric_limits<double>::max())
			min_edge = distance;

		const double ux = dx / distance;
		const double uy = dy / distance;
		const double base_offset = std::max(1.e-8, 1.e-6 * min_edge);
		for (double factor : {1.0, 10.0, 100.0, 1000.0})
		{
			const double offset = std::min(0.25 * distance, base_offset * factor);
			const double x_try = x + ux * offset;
			const double y_try = y + uy * offset;
			if (Grid4.Ifingrid(tri_index, x_try, y_try))
			{
				x = x_try;
				y = y_try;
				return true;
			}
		}
		return already_inside;
	}

	int findTriangleTowardCentroid(int tri_index, double x, double y)
	{
		if (nudgePointInsideTriangle(tri_index, x, y))
			return tri_index;
		return -1;
	}

	bool nearestTriangleEdgeCrossing(int tri_index,
									 double x0, double y0,
									 double x1, double y1,
									 int &edge_out,
									 double &secx,
									 double &secy,
									 double &fraction)
	{
		if (tri_index < 0 || static_cast<std::size_t>(tri_index) >= Grid4.tris_.size())
			return false;
		const double dx = x1 - x0;
		const double dy = y1 - y0;
		if (std::hypot(dx, dy) <= 1.e-20)
			return false;

		bool found = false;
		double best_t = std::numeric_limits<double>::max();
		const auto &tri = Grid4.tris_[tri_index];
		for (int edge = 0; edge < 3; ++edge)
		{
			const auto &a = Grid4.nodes_[tri.v[edge]];
			const auto &b = Grid4.nodes_[tri.v[(edge + 1) % 3]];
			const double ex = b.r - a.r;
			const double ey = b.z - a.z;
			const double denom = dx * ey - dy * ex;
			if (std::abs(denom) < 1.e-20)
				continue;
			const double ax = a.r - x0;
			const double ay = a.z - y0;
			const double t = (ax * ey - ay * ex) / denom;
			const double u = (ax * dy - ay * dx) / denom;
			if (t < -1.e-10 || t > 1.0 + 1.e-12 || u < -1.e-10 || u > 1.0 + 1.e-10)
				continue;
			double candidate_t = t;
			if (candidate_t <= 1.e-12)
			{
				const double cx =
					(Grid4.nodes_[tri.v[0]].r + Grid4.nodes_[tri.v[1]].r + Grid4.nodes_[tri.v[2]].r) / 3.0;
				const double cy =
					(Grid4.nodes_[tri.v[0]].z + Grid4.nodes_[tri.v[1]].z + Grid4.nodes_[tri.v[2]].z) / 3.0;
				const double inside_side = ex * (cy - a.z) - ey * (cx - a.r);
				const double endpoint_side = ex * (y1 - a.z) - ey * (x1 - a.r);
				if (inside_side * endpoint_side >= 0.0)
					continue;
				candidate_t = 0.0;
			}
			if (candidate_t < best_t)
			{
				found = true;
				best_t = candidate_t;
				edge_out = edge;
				secx = x0 + candidate_t * dx;
				secy = y0 + candidate_t * dy;
			}
		}
		if (found)
			fraction = best_t;
		return found;
	}

	double segmentFraction(double x0, double y0, double x1, double y1, double x, double y)
	{
		const double dx = x1 - x0;
		const double dy = y1 - y0;
		const double denom = dx * dx + dy * dy;
		if (!std::isfinite(denom) || denom <= 1.e-30)
			return 0.0;
		const double fraction = ((x - x0) * dx + (y - y0) * dy) / denom;
		if (fraction < 0.0)
			return 0.0;
		if (fraction > 1.0)
			return 1.0;
		return fraction;
	}

	struct TransparentBoundaryEdge
	{
		int tri;
		int tag;
		double x0;
		double y0;
		double x1;
		double y1;
	};

	const std::vector<TransparentBoundaryEdge> &transparentBoundaryEdges()
	{
		static std::vector<TransparentBoundaryEdge> edges;
		static std::size_t cached_triangle_count = std::numeric_limits<std::size_t>::max();
		if (cached_triangle_count == Grid4.tris_.size())
			return edges;

		edges.clear();
		cached_triangle_count = Grid4.tris_.size();
		for (std::size_t tri_index = 0; tri_index < Grid4.tris_.size(); ++tri_index)
		{
			const auto &tri = Grid4.tris_[tri_index];
			for (int edge = 0; edge < 3; ++edge)
			{
				const int tag = Grid4.lines_info(static_cast<int>(tri_index), edge);
				if (tag != -1 && tag != -2)
					continue;
				const auto &a = Grid4.nodes_[tri.v[edge]];
				const auto &b = Grid4.nodes_[tri.v[(edge + 1) % 3]];
				edges.push_back({static_cast<int>(tri_index), tag, a.r, a.z, b.r, b.z});
			}
		}
		return edges;
	}

	bool raySegmentIntersection(double origin_x, double origin_y,
								double direction_x, double direction_y,
								double segment_x0, double segment_y0,
								double segment_x1, double segment_y1,
								double &distance, double &hit_x, double &hit_y)
	{
		const double segment_dx = segment_x1 - segment_x0;
		const double segment_dy = segment_y1 - segment_y0;
		const double denominator = direction_x * segment_dy - direction_y * segment_dx;
		if (std::abs(denominator) < 1.e-14)
			return false;

		const double offset_x = segment_x0 - origin_x;
		const double offset_y = segment_y0 - origin_y;
		const double ray_distance =
			(offset_x * segment_dy - offset_y * segment_dx) / denominator;
		const double segment_fraction =
			(offset_x * direction_y - offset_y * direction_x) / denominator;
		if (ray_distance <= 1.e-12 || segment_fraction < -1.e-10 || segment_fraction > 1.0 + 1.e-10)
			return false;

		distance = ray_distance;
		hit_x = origin_x + ray_distance * direction_x;
		hit_y = origin_y + ray_distance * direction_y;
		return std::isfinite(distance) && std::isfinite(hit_x) && std::isfinite(hit_y);
	}

	bool pointOnSegment(double point_x, double point_y,
						double segment_x0, double segment_y0,
						double segment_x1, double segment_y1,
						double tolerance = 1.e-7)
	{
		const double segment_dx = segment_x1 - segment_x0;
		const double segment_dy = segment_y1 - segment_y0;
		const double length_squared =
			segment_dx * segment_dx + segment_dy * segment_dy;
		if (!(length_squared > 0.) || !std::isfinite(length_squared))
			return false;
		const double fraction =
			((point_x - segment_x0) * segment_dx +
			 (point_y - segment_y0) * segment_dy) /
			length_squared;
		if (fraction < -tolerance || fraction > 1. + tolerance)
			return false;
		const double nearest_x =
			segment_x0 + std::max(0., std::min(1., fraction)) * segment_dx;
		const double nearest_y =
			segment_y0 + std::max(0., std::min(1., fraction)) * segment_dy;
		return std::hypot(point_x - nearest_x, point_y - nearest_y) <=
			   tolerance;
	}

	bool skipImmediateSurfaceRehit(
		bool same_surface, double distance,
		double inward_velocity, double speed_rz)
	{
		const double grazing_tolerance =
			1.e-12 * std::max(1., speed_rz);
		return same_surface && distance <= 1.e-7 &&
			   inward_velocity >= -grazing_tolerance;
	}

	bool rayEntersTriangle(int tri_index, double hit_x, double hit_y,
							 double direction_x, double direction_y)
	{
		for (double offset : {1.e-8, 1.e-7, 1.e-6, 1.e-5})
			if (Grid4.Ifingrid(tri_index,
							 hit_x + offset * direction_x,
							 hit_y + offset * direction_y))
				return true;
		return false;
	}

	double h2IonElasticSigmaV(double relative_speed)
	{
		if (!(relative_speed > 0.) || !std::isfinite(relative_speed))
			return 0.;
		const double proton_lab_energy = 0.5 * Hmass * relative_speed * relative_speed / qe;
		return R0_3T_H1.cal(0., proton_lab_energy) * relative_speed;
	}

	double h2IonElasticSigmaVUpperBound()
	{
		static const double upper_bound = []()
		{
			double maximum = 0.;
			const double log_min_energy = std::log(1.e-8);
			const double log_max_energy = std::log(1.e8);
			for (int point = 0; point <= 1024; ++point)
			{
				const double energy = std::exp(
					log_min_energy + (log_max_energy - log_min_energy) * point / 1024.);
				const double speed = std::sqrt(2. * qe * energy / Hmass);
				maximum = std::max(maximum, R0_3T_H1.cal(0., energy) * speed);
			}
			return 1.1 * maximum;
		}();
		return upper_bound;
	}

	struct GaussLegendreRule
	{
		std::array<double, 16> nodes{};
		std::array<double, 16> weights{};

		GaussLegendreRule()
		{
			constexpr int order = 16;
			for (int i = 0; i < order / 2; ++i)
			{
				double root = std::cos(pi * (i + 0.75) / (order + 0.5));
				double derivative = 0.;
				for (int iteration = 0; iteration < 20; ++iteration)
				{
					double p0 = 1.;
					double p1 = root;
					for (int degree = 2; degree <= order; ++degree)
					{
						const double p2 = ((2. * degree - 1.) * root * p1 -
										   (degree - 1.) * p0) /
										  degree;
						p0 = p1;
						p1 = p2;
					}
					derivative = order * (root * p1 - p0) / (root * root - 1.);
					const double next = root - p1 / derivative;
					if (std::abs(next - root) < 1.e-15)
					{
						root = next;
						break;
					}
					root = next;
				}
				const double weight = 1. / ((1. - root * root) * derivative * derivative);
				nodes[i] = 0.5 * (1. - root);
				nodes[order - 1 - i] = 0.5 * (1. + root);
				weights[i] = weight;
				weights[order - 1 - i] = weight;
			}
		}
	};

	bool h2IonElasticClosestApproach(
		double relative_energy_eV, double impact_parameter,
		double &closest_approach, bool &used_refined_bracket)
	{
		used_refined_bracket = false;
		if (!(relative_energy_eV > 0.) || !(impact_parameter >= 0.))
			return false;
		auto orbit_function = [relative_energy_eV, impact_parameter](double radius)
		{
			return 1. - R0_3T_H0.potential(radius) / relative_energy_eV -
				   Tools::sqr(impact_parameter / radius);
		};

		double outer_radius = std::max(100., 10. * impact_parameter + 20.);
		double outer_value = orbit_function(outer_radius);
		for (int expansion = 0; expansion < 8 && !(outer_value > 0.); ++expansion)
		{
			outer_radius *= 2.;
			outer_value = orbit_function(outer_radius);
		}
		if (!(outer_value > 0.))
			return false;

		const double minimum_radius = 1.e-3;
		double positive_radius = outer_radius;
		double positive_value = outer_value;
		auto solve_bracket = [&](double negative_radius,
							 double positive_outer_radius)
		{
			double lower = negative_radius;
			double upper = positive_outer_radius;
			for (int iteration = 0; iteration < 80; ++iteration)
			{
				const double middle = 0.5 * (lower + upper);
				if (orbit_function(middle) > 0.)
					upper = middle;
				else
					lower = middle;
			}
			closest_approach = 0.5 * (lower + upper);
			return std::isfinite(closest_approach) &&
				   closest_approach > 0.;
		};
		for (int point = 1; point <= 192; ++point)
		{
			const double fraction = point / 192.;
			const double radius = outer_radius *
				std::pow(minimum_radius / outer_radius, fraction);
			const double value = orbit_function(radius);
			if (value <= 0. && positive_value > 0.)
				return solve_bracket(radius, positive_radius);

			constexpr double near_turning_point = 0.1;
			if (value > 0. && positive_value > 0. &&
				std::min(value, positive_value) < near_turning_point)
			{
				double refined_positive_radius = positive_radius;
				double refined_positive_value = positive_value;
				for (int subinterval = 1; subinterval <= 16; ++subinterval)
				{
					const double refined_fraction =
						static_cast<double>(subinterval) / 16.;
					const double refined_radius =
						positive_radius * std::pow(
							radius / positive_radius, refined_fraction);
					const double refined_value =
						orbit_function(refined_radius);
					if (refined_value <= 0. &&
						refined_positive_value > 0.)
					{
						used_refined_bracket = true;
						return solve_bracket(
							refined_radius,
							refined_positive_radius);
					}
					refined_positive_radius = refined_radius;
					refined_positive_value = refined_value;
				}
			}
			positive_radius = radius;
			positive_value = value;
		}
		return false;
	}

	enum class H0ScatteringFailure
	{
		None,
		InvalidInput,
		CrossSection,
		ClosestApproach,
		Radicand
	};

	struct H0ScatteringDiagnostic
	{
		H0ScatteringFailure failure{H0ScatteringFailure::None};
		double proton_lab_energy_eV{0.};
		double relative_energy_eV{0.};
		double impact_parameter_bohr{0.};
		double closest_approach_bohr{0.};
		double minimum_radicand{std::numeric_limits<double>::infinity()};
		bool used_refined_bracket{false};
	};

	const char *h0ScatteringFailureName(H0ScatteringFailure failure)
	{
		switch (failure)
		{
		case H0ScatteringFailure::None:
			return "none";
		case H0ScatteringFailure::InvalidInput:
			return "invalid_input";
		case H0ScatteringFailure::CrossSection:
			return "cross_section";
		case H0ScatteringFailure::ClosestApproach:
			return "closest_approach";
		case H0ScatteringFailure::Radicand:
			return "radicand";
		}
		return "unknown";
	}

	double h2IonElasticScatteringCosine(
		double relative_speed, double neutral_mass, double ion_mass,
		H0ScatteringDiagnostic *diagnostic = nullptr)
	{
		H0ScatteringDiagnostic local_diagnostic;
		H0ScatteringDiagnostic &state =
			diagnostic ? *diagnostic : local_diagnostic;
		if (!(relative_speed > 0.) || !std::isfinite(relative_speed) ||
			!(neutral_mass > 0.) || !(ion_mass > 0.))
		{
			state.failure = H0ScatteringFailure::InvalidInput;
			return std::numeric_limits<double>::quiet_NaN();
		}
		// H.1 is tabulated against the equivalent proton laboratory energy.
		const double proton_lab_energy = 0.5 * Hmass * relative_speed * relative_speed / qe;
		state.proton_lab_energy_eV = proton_lab_energy;
		const double total_cross_section = R0_3T_H1.cal(0., proton_lab_energy);
		constexpr double bohr_radius_m = 5.29177210903e-11;
		if (!(total_cross_section > 0.) || !std::isfinite(total_cross_section))
		{
			state.failure = H0ScatteringFailure::CrossSection;
			return std::numeric_limits<double>::quiet_NaN();
		}
		const double maximum_impact_parameter =
			std::sqrt(total_cross_section / pi) / bohr_radius_m;
		const double impact_parameter = maximum_impact_parameter * std::sqrt(Tools::Random());
		state.impact_parameter_bohr = impact_parameter;
		// VELOEL evaluates the H.0 potential with the actual test/background
		// reduced mass, including isotope substitution.
		const double reduced_mass =
			neutral_mass * ion_mass / (neutral_mass + ion_mass);
		const double relative_energy =
			0.5 * reduced_mass * relative_speed * relative_speed / qe;
		state.relative_energy_eV = relative_energy;
		double closest_approach = 0.;
		if (!h2IonElasticClosestApproach(
				relative_energy, impact_parameter,
				closest_approach, state.used_refined_bracket))
		{
			state.failure = H0ScatteringFailure::ClosestApproach;
			return std::numeric_limits<double>::quiet_NaN();
		}
		state.closest_approach_bohr = closest_approach;
		if (impact_parameter <= 1.e-14)
			return -1.;

		static const GaussLegendreRule quadrature;
		double integral = 0.;
		for (std::size_t node = 0; node < quadrature.nodes.size(); ++node)
		{
			const double t = quadrature.nodes[node];
			const double x = 1. - t * t;
			const double radius = closest_approach / x;
			const double radicand =
				1. - R0_3T_H0.potential(radius) / relative_energy -
				Tools::sqr(impact_parameter / radius);
			state.minimum_radicand =
				std::min(state.minimum_radicand, radicand);
			if (!std::isfinite(radicand) || radicand < -1.e-8)
			{
				state.failure = H0ScatteringFailure::Radicand;
				return std::numeric_limits<double>::quiet_NaN();
			}
			integral += quadrature.weights[node] *
						2. * t / std::sqrt(std::max(radicand, 1.e-14));
		}
		const double deflection =
			pi - 2. * impact_parameter / closest_approach * integral;
		return std::clamp(std::cos(deflection), -1., 1.);
	}

	struct BacksideWallCrossing
	{
		int wall{-1};
		double fraction{0.};
	};

	bool wallHitOverlapsTargetEdge(int tri_index, int wall_index,
								   double hit_x, double hit_y)
	{
		if (tri_index < 0 || static_cast<std::size_t>(tri_index) >= Grid4.tris_.size() ||
			wall_index < 0 || wall_index >= Grid4.Wall_.Wall_num())
			return false;

		const auto &wall = Grid4.Wall_.Segment(wall_index);
		const double wall_dx = wall[2] - wall[0];
		const double wall_dy = wall[3] - wall[1];
		const double wall_length = std::hypot(wall_dx, wall_dy);
		if (wall_length <= 1.e-20)
			return false;

		// GEOUSR replaces additional-wall pieces that overlap a SOLPS target.
		// The exported wall polyline retains those pieces, so defer crossings in
		// the narrow overlap band to the triangle target edge.
		constexpr double target_overlap_tolerance = 2.5e-4;
		constexpr double parallel_sine_tolerance = 2.e-2;
		const auto &tri = Grid4.tris_[tri_index];
		for (int edge = 0; edge < 3; ++edge)
		{
			const int line_info = Grid4.lines_info(tri_index, edge);
			if (line_info != 3 && line_info != 4)
				continue;

			const auto &a = Grid4.nodes_[tri.v[edge]];
			const auto &b = Grid4.nodes_[tri.v[(edge + 1) % 3]];
			const double edge_dx = b.r - a.r;
			const double edge_dy = b.z - a.z;
			const double edge_length2 = edge_dx * edge_dx + edge_dy * edge_dy;
			const double edge_length = std::sqrt(edge_length2);
			if (edge_length <= 1.e-20)
				continue;

			const double parallel_sine = std::abs(
				wall_dx * edge_dy - wall_dy * edge_dx) /
				(wall_length * edge_length);
			if (parallel_sine > parallel_sine_tolerance)
				continue;

			const double projection =
				((hit_x - a.r) * edge_dx + (hit_y - a.z) * edge_dy) /
				edge_length2;
			const double projection_margin = target_overlap_tolerance / edge_length;
			if (projection < -projection_margin || projection > 1. + projection_margin)
				continue;

			const double nearest_x = a.r + std::clamp(projection, 0., 1.) * edge_dx;
			const double nearest_y = a.z + std::clamp(projection, 0., 1.) * edge_dy;
			if (std::hypot(hit_x - nearest_x, hit_y - nearest_y) <=
				target_overlap_tolerance)
				return true;
		}
		return false;
	}

	bool earliestWallHitInTri(int tri_index,
							  double x0, double y0,
							  double x1, double y1,
							  double velocity_x,
							  double velocity_y,
							  int &wall_index,
							  double &hit_x,
							  double &hit_y,
							  double &fraction,
							  std::vector<BacksideWallCrossing> &backside_crossings)
	{
		// On the wide grid the wall polygon coincides with the boundary edges of the
		// triangulation, which are handled as target faces by Caltrace_Tri().
		if (WideGridMode)
			return false;
		const auto &candidates = Grid4.WallCandidatesForTri(tri_index);
		if (candidates.empty())
			return false;
		const double min_x = std::min(x0, x1);
		const double max_x = std::max(x0, x1);
		const double min_y = std::min(y0, y1);
		const double max_y = std::max(y0, y1);
		bool found = false;
		double best_fraction = std::numeric_limits<double>::max();
		for (int candidate : candidates)
		{
			const auto &bounds = Grid4.Wall_.Bounds(candidate);
			if (max_x < bounds[0] || bounds[1] < min_x || max_y < bounds[2] || bounds[3] < min_y)
				continue;
			const auto &wall = Grid4.Wall_.Segment(candidate);
			double secx = 0.;
			double secy = 0.;
			if (!Tools::getLineSegmentIntersection(x0, y0, x1, y1, wall[0], wall[1], wall[2], wall[3], secx, secy))
				continue;
			if (!Grid4.Ifingrid(tri_index, secx, secy))
				continue;
			if (wallHitOverlapsTargetEdge(tri_index, candidate, secx, secy))
				continue;
			const double candidate_fraction = segmentFraction(x0, y0, x1, y1, secx, secy);
			if (candidate_fraction <= 1.e-10 || candidate_fraction > 1.0)
				continue;
			const double outward_velocity =
				velocity_x * Grid4.Wall_.Sin_Wall(candidate) -
				velocity_y * Grid4.Wall_.Cos_Wall(candidate);
			if (K_EireneWallSide == 2 && outward_velocity < 0.)
			{
				backside_crossings.push_back({candidate, candidate_fraction});
				continue;
			}
			if (candidate_fraction < best_fraction)
			{
				found = true;
				best_fraction = candidate_fraction;
				wall_index = candidate;
				hit_x = secx;
				hit_y = secy;
				fraction = candidate_fraction;
			}
		}
		if (found)
			backside_crossings.erase(
				std::remove_if(backside_crossings.begin(), backside_crossings.end(),
					[best_fraction](const BacksideWallCrossing &crossing)
					{ return crossing.fraction >= best_fraction; }),
				backside_crossings.end());
		return found;
	}

	int resolveTargetIndex(int tri_index, int line_info,
						   double hit_x, double hit_y, int radial_hint)
	{
		if (line_info != 3 && line_info != 4)
			throw std::logic_error("resolveTargetIndex requires a target boundary");
		if (WideGridMode)
		{
			// every wide-grid target is a single triangle edge; pick the edge nearest to the hit
			int best = -1;
			double best_distance2 = std::numeric_limits<double>::infinity();
			for (int edge = 0; edge < 3; ++edge)
			{
				const int target = Grid4.wide_target_from_edge(tri_index, edge);
				if (target < 0 || Grid4.lines_info(tri_index, edge) != line_info)
					continue;
				const double dx = hit_x - Grid4.Mid_Target(target, 0);
				const double dy = hit_y - Grid4.Mid_Target(target, 1);
				if (dx * dx + dy * dy < best_distance2)
				{
					best_distance2 = dx * dx + dy * dy;
					best = target;
				}
			}
			if (best < 0)
				throw std::logic_error("Wide-grid target boundary edge has no target");
			return best;
		}

		const int first_target = line_info == 3 ? 0 : N_radial;
		const int last_target = std::min(first_target + N_radial, Grid4.Num_Target());
		const int hinted_target =
			radial_hint >= 0 && radial_hint < N_radial &&
					first_target + radial_hint < last_target
				? first_target + radial_hint
				: -1;
		if (hinted_target >= 0 && Grid4.targetIndex(hinted_target, 0) == tri_index)
			return hinted_target;

		int nearest_target = -1;
		double nearest_distance2 = std::numeric_limits<double>::infinity();
		auto consider = [&](int target)
		{
			const double dx = hit_x - Grid4.Mid_Target(target, 0);
			const double dy = hit_y - Grid4.Mid_Target(target, 1);
			const double distance2 = dx * dx + dy * dy;
			if (distance2 < nearest_distance2)
			{
				nearest_distance2 = distance2;
				nearest_target = target;
			}
		};

		for (int target = first_target; target < last_target; ++target)
			if (Grid4.targetIndex(target, 0) == tri_index)
				consider(target);
		if (nearest_target >= 0)
			return nearest_target;

		if (hinted_target >= 0)
			return hinted_target;

		for (int target = first_target; target < last_target; ++target)
			consider(target);
		if (nearest_target < 0)
			throw std::logic_error("No target segment is available for target boundary");
		return nearest_target;
	}

	int zoneFromB2Index(int i, int j)
	{
		if (WideGridMode)
		{
			// B2 regions of the wide grid: 1/5 inner/outer rims next to the core boundary,
			// 2/6 inner/outer far SOL, 4/7 upper corners, 3/8 lower inner/outer divertor.
			switch (Grid4.wide_cell_region(i))
			{
			case 1:
			case 5:
				return 2;
			case 3:
				return 4;
			case 8:
				return 5;
			default:
				return 3;
			}
		}
		if (j >= N_radial / 2 && j <= radialLastIndex())
			return 3;
		if (i <= 24)
			return 4;
		if (i <= 72)
			return 2;
		return 5;
	}

	void synchronizeMesh3LocationFromTriangle(int tri_index, int xy[3], int &zone)
	{
		if (tri_index >= 0 && static_cast<std::size_t>(tri_index) < Grid4.tris_.size() &&
			Grid4.if_in_plasmagrid(tri_index) == 1)
		{
			const int b2_i = Grid4.b2_index(tri_index, 0);
			const int b2_j = Grid4.b2_index(tri_index, 1);
			if (b2_i >= 0 && b2_i < N_poloidal && b2_j >= 0 && b2_j < N_radial)
			{
				xy[0] = b2_i;
				xy[1] = b2_j;
				zone = zoneFromB2Index(b2_i, b2_j);
				return;
			}
		}
		xy[0] = -1;
		xy[1] = -1;
		zone = 6;
	}

	void setDWTrimDirection(std::vector<double> &velocity,
							const DWReflectionSample &sample,
							double wall_cos, double wall_sin,
							const double reference_direction[3],
							bool orient_normal_against_reference = false)
	{
		double normal[3] = {-wall_sin, wall_cos, 0.0};
		if (orient_normal_against_reference &&
			reference_direction[0] * normal[0] +
					reference_direction[1] * normal[1] +
					reference_direction[2] * normal[2] >
				0.0)
		{
			for (double &component : normal)
				component = -component;
		}
		const double normal_projection =
			reference_direction[0] * normal[0] +
			reference_direction[1] * normal[1] +
			reference_direction[2] * normal[2];
		double tangent[3] = {
			reference_direction[0] - normal_projection * normal[0],
			reference_direction[1] - normal_projection * normal[1],
			reference_direction[2] - normal_projection * normal[2]};
		double tangent_length = std::sqrt(
			tangent[0] * tangent[0] + tangent[1] * tangent[1] +
			tangent[2] * tangent[2]);
		if (tangent_length < 1e-20)
		{
			tangent[0] = wall_cos;
			tangent[1] = wall_sin;
			tangent[2] = 0.0;
			tangent_length = 1.0;
		}
		for (double &component : tangent)
			component /= tangent_length;

		const double transverse[3] = {
			normal[1] * tangent[2] - normal[2] * tangent[1],
			normal[2] * tangent[0] - normal[0] * tangent[2],
			normal[0] * tangent[1] - normal[1] * tangent[0]};
		const double cos_polar = std::max(0.0, std::min(1.0, sample.cos_polar));
		const double sin_polar =
			std::sqrt(std::max(0.0, 1.0 - cos_polar * cos_polar));
		const double cos_azimuth =
			std::max(-1.0, std::min(1.0, sample.cos_azimuth));
		const double sin_azimuth =
			Tools::randomSign() *
			std::sqrt(std::max(0.0, 1.0 - cos_azimuth * cos_azimuth));

		for (int component = 0; component < 3; ++component)
			velocity[component] =
				cos_polar * normal[component] +
				sin_polar * (cos_azimuth * tangent[component] +
							 sin_azimuth * transverse[component]);
	}
}

string sourceStratumName(SourceStratum source)
{
	switch (source)
	{
	case SourceStratum::IT:
		return "IT";
	case SourceStratum::OT:
		return "OT";
	case SourceStratum::MCW:
		return "MCW";
	case SourceStratum::Recombination:
		return "Recombination";
	case SourceStratum::Puff:
		return "Puff";
	case SourceStratum::Methane:
		return "Methane";
	case SourceStratum::Carbon:
		return "Carbon";
	case SourceStratum::Argon:
		return "Argon";
	case SourceStratum::PlasmaBoundary:
		return "PlasmaBoundary";
	case SourceStratum::PFRSide1:
		return "PFRSide1";
	case SourceStratum::PFRSide2:
		return "PFRSide2";
	case SourceStratum::OuterSide:
		return "OuterSide";
	case SourceStratum::Core:
		return "Core";
	default:
		return "Unknown";
	}
}

void Particle::InitDBoundarySource(
	int source_segment, double represented_particles)
{
	if (this != &D && this != &D2)
		throw std::logic_error("D boundary source can only launch D or D2");
	if (!(represented_particles > 0.) || !std::isfinite(represented_particles))
		throw std::invalid_argument("D boundary source history weight is invalid");

	const DBoundarySourceSegment &source =
		D_BoundarySource.Segment(static_cast<std::size_t>(source_segment));
	switch (source.region)
	{
	case DBoundarySourceRegion::PFRSide1:
		source_stratum_ = SourceStratum::PFRSide1;
		break;
	case DBoundarySourceRegion::PFRSide2:
		source_stratum_ = SourceStratum::PFRSide2;
		break;
	case DBoundarySourceRegion::OuterSide:
		source_stratum_ = SourceStratum::OuterSide;
		break;
	}
	primary_source_stratum_ = source_stratum_;

	split_depth_ = 0;
	importance_region_ = -1;
	ww_importance_ = 0.;
	ww_region_ = -1;
	in_additional_cell_ = false;
	additional_cell_exit_tag_ = 0;
	D2p_origin_channel_ = 0;
	Charge_ = 0;
	ChargeTag_ = 0;
	fate_[0] = 2;
	sourcePar_[0] = 1;
	boundary_start_ = 0;
	IfColl_ = 0;
	IfFlightOut_ = 0;
	Weight_ = 1.;
	NumPar_now = represented_particles;

	const double position_fraction = Tools::Random();
	X_[0] = source.x0 + position_fraction * (source.x1 - source.x0);
	X_[1] = source.y0 + position_fraction * (source.y1 - source.y0);
	X_[2] = 0.;
	if (DBoundaryLaunchModel == 1)
	{
		if (this != &D)
			throw std::logic_error("Direct D boundary outflow cannot launch D2");
		const int outward_triangle =
			Grid4.tris_[source.triangle].neigh[3 * source.edge];
		if (outward_triangle < 0 ||
			static_cast<std::size_t>(outward_triangle) >= Grid4.tris_.size())
			throw std::runtime_error(
				"Direct D boundary outflow has no exterior triangle");
		Tri_Index_ = outward_triangle;
		if (!nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]))
			throw std::runtime_error(
				"Cannot place direct D boundary outflow in exterior triangle");
		synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
		GridIndex_ = -1;

		const auto outflow = SampleDPlasmaBoundaryOutflow(
			source.plasma_i, source.plasma_j,
			source.tangent_cos, source.tangent_sin,
			Tools::Random(), Tools::Random(), Tools::Random());
		for (int component = 0; component < 3; ++component)
			V_[component] = outflow.velocity[component];
		Tn_ = (2. / 3.) * outflow.energy_eV;
		importance_region_ = PhysicalImportanceRegion();
		recordSourceLaunch();
		return;
	}

	Tri_Index_ = source.triangle;
	if (!nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]))
		throw std::runtime_error("Cannot place D boundary source inside plasma triangle");
	XY_[0] = source.grid_i;
	XY_[1] = source.grid_j;
	Zone_ = zoneFromB2Index(XY_[0], XY_[1]);
	GridIndex_ = gridIndex2D(XY_[0], XY_[1]);

	double speed = 0.;
	if (this == &D)
	{
		// Keep the ILIIN=-3 interface source consistent with Prepare();
		// D_on_W applies to target and material-wall reflections instead.
		Tools::IncidentFluxSample incident;
		if (DTargetIncidentModel == 0)
		{
			incident.energy_eV =
				2. * Ti[source.plasma_i][source.plasma_j] +
				3. * Te[source.plasma_i][source.plasma_j];
			incident.angle_deg = Tools::CalBFieldToWallNormalAngle(
				B[source.plasma_i][source.plasma_j][0],
				B[source.plasma_i][source.plasma_j][1],
				B[source.plasma_i][source.plasma_j][2],
				source.tangent_cos, source.tangent_sin);
		}
		else if (DTargetIncidentModel == 2)
		{
			incident.energy_eV = EireneRadialBoundaryIncidentEnergy(
				source.plasma_i, source.plasma_j);
			incident.angle_deg = 0.;
		}
		else
		{
			Tools::IncidentFluxSample best_incident;
			double best_probability = -1.;
			bool accepted = false;
			for (int attempt = 0; attempt < DTargetIncidentSamples; ++attempt)
			{
                // Interface strata 3-5 use NEMODS=6, without the
                // NEMODS=7 sheath acceleration applied at targets.
                incident = SampleDPlasmaBoundaryOutflow(
                    source.plasma_i, source.plasma_j,
                    source.tangent_cos, source.tangent_sin,
					Tools::Random(), Tools::Random(), Tools::Random());
				const double probability = std::min(
					std::max(0., coeff_ercyc_wall),
					EireneDFeReflection::ReflectionProbability(
						incident.energy_eV, incident.angle_deg));
				if (probability > best_probability)
				{
					best_probability = probability;
					best_incident = incident;
				}
				if (Tools::Random() <= probability)
				{
					accepted = true;
					break;
				}
			}
			if (!accepted)
				incident = best_incident;
		}
		const double reflected_energy = EireneDFeReflection::SampleReflectedEnergy(
			incident.energy_eV, incident.angle_deg,
			Tools::Random());
		Tn_ = (2. / 3.) * reflected_energy;
		speed = std::sqrt(2. * qe * std::max(0., reflected_energy) / mass_);
		Tools::calculateReflectionVelocity(
			V_, source.tangent_cos, source.tangent_sin, 0);
	}
	else
	{
		const double ewall = this == &D2
			? D2InterfaceEWALLEV : -EireneDFeReflection::ThermalTemperatureEV;
		if (ewall < 0.)
		{
			Tn_ = -ewall;
			speed = Tools::MaxwellianFluxSpeed(Tn_, mass_);
		}
		else
		{
			Tn_ = (2. / 3.) * ewall;
			speed = std::sqrt(2. * qe * ewall / mass_);
		}
		Tools::calculateReflectionVelocity(
			V_, source.tangent_cos, source.tangent_sin, 0);
	}
	for (double &component : V_)
		component *= speed;
	importance_region_ = PhysicalImportanceRegion();
	recordSourceLaunch();
}

Particle::Particle()
{
	V_.resize(3, 0.0);
}

Particle::Particle(string particle_name, double mass, int MaxCharge, int Index)
{
	name_ = particle_name;
	mass_ = mass;
	Index_ = Index;
	Zone_ = 0;
	MaxCharge_ = MaxCharge;
	ChargeTag_ = 0;
	V_.resize(3, 0.0);
}

void Particle::allocateStorage()
{
	if (owns_storage_)
		return;
	owns_storage_ = true;
	Num_array_ = 0;
	V_.resize(3, 0.0);
	/*for (double i = 0.1; i <= 0.9; i = i + 0.1)
	{
		T_array_.push_back(i);
		Num_array_ += 1;
		// std::cout << i << '\t' << Num_array_ << endl;
	}*/
	// std::cout << endl;
	for (int i = 1; i <= 50; i++)
	{
		T_array_.push_back((double)i);
		Num_array_ += 1;
		// std::cout << i << '\t' << Num_array_ << endl;
	}
	const std::size_t fluxCells = static_cast<std::size_t>(gridCellCount()) * 4;
	n_Flux_Grid_.assign(fluxCells, 0.0);
	T_Flux_Grid_.assign(fluxCells, 0.0);
	const std::size_t chargeStates = static_cast<std::size_t>(MaxCharge_ + 1);
	launchedWeightByStratum_.assign(chargeStates, {});
	launchedEventsByStratum_.assign(chargeStates, {});
	b2TrackLengthByStratum_.assign(chargeStates, {});
	pendingB2TrackLengthByStratum_.assign(chargeStates, {});
	b2EnergyByStratum_.assign(chargeStates, {});
	pendingB2EnergyByStratum_.assign(chargeStates, {});
	const std::size_t sourceCount = static_cast<std::size_t>(SourceStratum::Count);
	b2TrackLengthByCellAndStratum_.assign(
		static_cast<std::size_t>(gridCellCount()) * chargeStates * sourceCount, 0.0);
	triTrackLengthByStratum_.assign(chargeStates, {});
	pendingTriTrackLengthByStratum_.assign(chargeStates, {});
	triEnergyByStratum_.assign(chargeStates, {});
	pendingTriEnergyByStratum_.assign(chargeStates, {});
	targetLaunchAudit_.assign(static_cast<std::size_t>(TargetCount()), {});
	targetReemissionByPrimarySourceAudit_.assign(
		static_cast<std::size_t>(TargetCount()) *
			static_cast<std::size_t>(SourceStratum::Count),
		{});
	targetReturnAudit_.assign(
		static_cast<std::size_t>(TargetCount()) *
			static_cast<std::size_t>(SourceStratum::Count) *
			static_cast<std::size_t>(TargetReturnGenerationBins),
		{});
	targetImpactBySourceAudit_.assign(
		static_cast<std::size_t>(TargetCount()) *
			static_cast<std::size_t>(SourceStratum::Count) *
			static_cast<std::size_t>(TargetImpactFateBins),
		{});
	const std::size_t target_count = static_cast<std::size_t>(TargetCount());
	targetImpactTransitionAudit_.assign(
		target_count * (target_count + 2) *
			static_cast<std::size_t>(TargetTransitionGenerationBins),
		{});
	const std::size_t gridCells = static_cast<std::size_t>(gridCellCount());
	const std::size_t scalarCells = gridCells * chargeStates;
	const std::size_t vectorCells = gridCells * 3 * chargeStates;

	nStorage_.assign(scalarCells, 0.0);
	TStorage_.assign(scalarCells, 0.0);
	EStorage_.assign(scalarCells, 0.0);
	sumNStorage_.assign(scalarCells, 0.0);
	sumEStorage_.assign(scalarCells, 0.0);
	lambdaStorage_.assign(scalarCells, 0.0);
	numVD1Storage_.assign(scalarCells, 0.0);
	lambdaMinStorage_.assign(chargeStates, 0.0);

	vGridStorage_.assign(vectorCells, 0.0);
	vD1Storage_.assign(vectorCells, 0.0);
	sumVStorage_.assign(vectorCells, 0.0);
	sumVD1Storage_.assign(vectorCells, 0.0);
	vCxIonBeforeStorage_.assign(vectorCells, 0.0);
	vCxIonAfterStorage_.assign(vectorCells, 0.0);
	vCxNeutralBeforeStorage_.assign(vectorCells, 0.0);
	vCxNeutralAfterStorage_.assign(vectorCells, 0.0);
	sumVCxIonBeforeStorage_.assign(vectorCells, 0.0);
	sumVCxIonAfterStorage_.assign(vectorCells, 0.0);
	sumVCxNeutralBeforeStorage_.assign(vectorCells, 0.0);
	sumVCxNeutralAfterStorage_.assign(vectorCells, 0.0);

	for (int i = 0; i < N_poloidal; ++i)
	{
		for (int j = 0; j < N_radial; ++j)
		{
			const std::size_t scalarOffset =
				(static_cast<std::size_t>(i) * N_radial + j) * chargeStates;
			n_[i][j] = nStorage_.data() + scalarOffset;
			T_[i][j] = TStorage_.data() + scalarOffset;
			E_[i][j] = EStorage_.data() + scalarOffset;
			Sum_n_[i][j] = sumNStorage_.data() + scalarOffset;
			Sum_E_[i][j] = sumEStorage_.data() + scalarOffset;
			lambda_[i][j] = lambdaStorage_.data() + scalarOffset;
			Num_V_D_1_[i][j] = numVD1Storage_.data() + scalarOffset;

			CollProb_[i][j].assign(MaxCharge_ + 1, 0.0);
			Totalcs_[i][j].assign(MaxCharge_ + 1, 0.0);
			Sum_n_array_[i][j].assign(MaxCharge_ + 1, {});

			for (int k = 0; k < 3; ++k)
			{
				const std::size_t vectorOffset =
					((static_cast<std::size_t>(i) * N_radial + j) * 3 + k) * chargeStates;
				V_Grid_[i][j][k] = vGridStorage_.data() + vectorOffset;
				V_D_1_[i][j][k] = vD1Storage_.data() + vectorOffset;
				Sum_V_[i][j][k] = sumVStorage_.data() + vectorOffset;
				Sum_V_D_1_[i][j][k] = sumVD1Storage_.data() + vectorOffset;
				V_Grid_CX_Ion_Be_[i][j][k] = vCxIonBeforeStorage_.data() + vectorOffset;
				V_Grid_CX_Ion_Af_[i][j][k] = vCxIonAfterStorage_.data() + vectorOffset;
				V_Grid_CX_Neu_Be_[i][j][k] = vCxNeutralBeforeStorage_.data() + vectorOffset;
				V_Grid_CX_Neu_Af_[i][j][k] = vCxNeutralAfterStorage_.data() + vectorOffset;
				Sum_V_CX_Ion_Be_[i][j][k] = sumVCxIonBeforeStorage_.data() + vectorOffset;
				Sum_V_CX_Ion_Af_[i][j][k] = sumVCxIonAfterStorage_.data() + vectorOffset;
				Sum_V_CX_Neu_Be_[i][j][k] = sumVCxNeutralBeforeStorage_.data() + vectorOffset;
				Sum_V_CX_Neu_Af_[i][j][k] = sumVCxNeutralAfterStorage_.data() + vectorOffset;
			}
			NumPar_Grid_[i][j] = 0;
		}
	}

	lambda_min_ = lambdaMinStorage_.data();

	Pump_.push_back(0);
	Pump_.push_back(0);
	Pump_.push_back(0);

	if (!K_BenchmarkCore)
		FT_.FluxTraInit(11, 200, 0.0, 1500, N_poloidal, N_radial, true, true); // 初始化 nRegion, nBin, eMin, eMax
}

std::size_t Particle::gridScalarIndex(int i, int j, int charge) const
{
	return (static_cast<std::size_t>(i) * N_radial + j) * (MaxCharge_ + 1) + charge;
}

std::size_t Particle::gridVectorIndex(int i, int j, int component, int charge) const
{
	return ((static_cast<std::size_t>(i) * N_radial + j) * 3 + component) * (MaxCharge_ + 1) + charge;
}

std::size_t Particle::triScalarIndex(int tri, int charge) const
{
	return static_cast<std::size_t>(tri) * (MaxCharge_ + 1) + charge;
}

std::size_t Particle::triVectorIndex(int tri, int component, int charge) const
{
	return (static_cast<std::size_t>(tri) * 3 + component) * (MaxCharge_ + 1) + charge;
}

std::size_t Particle::fluxGridIndex(int i, int j, int direction) const
{
	return (static_cast<std::size_t>(i) * N_radial + j) * 4 + direction;
}

Particle::~Particle() = default;

/// @brief Particle *this get Particle *A's All
/// @param A old Particle *
/// @param K *this Weight_/*A's Weight_, Default is 1
/// @param Charge *this Charge, Default is *A's
void Particle::Particlefrom(Particle *A, double K, int Charge)
{
	for (int i = 0; i < 3; i++)
	{
		X_[i] = A->X(i);
		X_new_[i] = A->X_new(i);
		V_[i] = A->V(i);
		// V_[i] = 0;
	}
	for (int i = 0; i < 8; i++)
	{
		V_Charge_[i] = A->V_Charge(i);
		// V_Charge_[i] = 0;
	}
	Zone_ = A->Zone();
	// Zone_new_ = A->Zone_new();
	XY_[0] = A->XY(0);
	XY_[1] = A->XY(1);
	Tri_Index_ = A->Tri_Index();

	Tn_ = A->Tn();
	// A neutral product carries the velocity just set by the producing reaction (e.g. the
	// Franck-Condon energy of D2 dissociation), not the parent's temperature: wall reflection
	// and the impact tallies use E = 1.5 Tn, and a stale D2 value (0.04-0.1 eV) would put every
	// dissociation atom below ERMIN.
	if (Charge == 0)
		Tn_ = 1.0 / 3.0 * mass_ * (Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
	source_stratum_ = A->sourceStratum();
	primary_source_stratum_ = A->primary_source_stratum_;
	primary_species_ = A->primary_species_;
	primary_history_id_ = A->primary_history_id_;
	has_last_cx_ = A->has_last_cx_;
	last_cx_pending_ = A->last_cx_pending_;
	last_cx_source_ = A->last_cx_source_;
	last_cx_triangle_ = A->last_cx_triangle_;
	last_cx_b2_i_ = A->last_cx_b2_i_;
	last_cx_b2_j_ = A->last_cx_b2_j_;
	last_cx_r_ = A->last_cx_r_;
	last_cx_z_ = A->last_cx_z_;
	last_cx_energy_before_eV_ = A->last_cx_energy_before_eV_;
	last_cx_energy_after_eV_ = A->last_cx_energy_after_eV_;
	last_cx_local_ni_m3_ = A->last_cx_local_ni_m3_;
	last_cx_local_Ti_eV_ = A->last_cx_local_Ti_eV_;
	last_cx_pitch_bin_ = A->last_cx_pitch_bin_;
	last_cx_poloidal_angle_bin_ = A->last_cx_poloidal_angle_bin_;
	last_cx_poloidal_fraction_bin_ =
		A->last_cx_poloidal_fraction_bin_;
	path_length_from_last_cx_m_ = A->path_length_from_last_cx_m_;
	ionization_optical_depth_from_last_cx_ =
		A->ionization_optical_depth_from_last_cx_;
	neutral_neutral_collisions_since_last_cx_ =
		A->neutral_neutral_collisions_since_last_cx_;
	neutral_D_collisions_since_last_cx_ =
		A->neutral_D_collisions_since_last_cx_;
	neutral_D2_collisions_since_last_cx_ =
		A->neutral_D2_collisions_since_last_cx_;
	neutral_neutral_energy_change_since_last_cx_eV_ =
		A->neutral_neutral_energy_change_since_last_cx_eV_;
	neutral_neutral_abs_energy_change_since_last_cx_eV_ =
		A->neutral_neutral_abs_energy_change_since_last_cx_eV_;
	cx_count_ = A->cx_count_;
	atom_cx_count_ = 0;
	cx_fate_pending_ = A->cx_fate_pending_;
	high_energy_cx_fate_pending_ = A->high_energy_cx_fate_pending_;
	subsequent_cx_transition_pending_ =
		A->subsequent_cx_transition_pending_;
	subsequent_cx_previous_birth_triangle_ =
		A->subsequent_cx_previous_birth_triangle_;
	subsequent_cx_previous_birth_energy_bin_ =
		A->subsequent_cx_previous_birth_energy_bin_;
	subsequent_cx_previous_source_ =
		A->subsequent_cx_previous_source_;
	subsequent_cx_fate_triangle_ = A->subsequent_cx_fate_triangle_;
	subsequent_cx_pre_energy_eV_ = A->subsequent_cx_pre_energy_eV_;
	for (int i = 0; i < 3; ++i)
		subsequent_cx_pre_velocity_[i] =
			A->subsequent_cx_pre_velocity_[i];
	subsequent_cx_represented_weight_ =
		A->subsequent_cx_represented_weight_;
	charged_intermediate_since_last_cx_ =
		A->charged_intermediate_since_last_cx_;
	if (has_last_cx_ && !last_cx_pending_ &&
		path_length_from_last_cx_m_ <= 1.e-12 && A->fate_[0] == 1)
		last_cx_pending_ = true;
	D2p_origin_channel_ = A->D2pOriginChannel();
	split_depth_ = A->split_depth_;
	importance_region_ = A->importance_region_;
	ww_importance_ = A->ww_importance_;
	ww_region_ = A->ww_region_;
	in_additional_cell_ = A->in_additional_cell_;
	additional_cell_exit_tag_ = A->additional_cell_exit_tag_;
	target_reemission_generation_ = A->target_reemission_generation_;
	distance_since_target_emission_ = A->distance_since_target_emission_;
	time_since_target_emission_ = A->time_since_target_emission_;
	last_reflection_surface_type_ = A->last_reflection_surface_type_;
	last_reflection_surface_index_ = A->last_reflection_surface_index_;
	reflection_generation_ = A->reflection_generation_;
	reflection_generation_at_last_cx_ =
		A->reflection_generation_at_last_cx_;

	// XY_new_[0] = A->XY_new(0);
	// XY_new_[1] = A->XY_new(1);
	boundary_start_ = A->boundary_start();
	//
	Weight_ = K * A->Weight();
	if (Charge == -100)
		Charge_ = A->Charge();
	else
		Charge_ = Charge;
}

void Particle::EnterAdditionalCell(int boundary_tag)
{
	in_additional_cell_ = true;
	additional_cell_exit_tag_ = boundary_tag;
	++additional_cell_exit_events_;
	additional_cell_exit_weight_ += diagnosticEventWeight();
	Tri_Index_ = -1;
	XY_[0] = -1;
	XY_[1] = -1;
	Zone_ = 6;
	IfColl_ = 0;
	IfFlightOut_ = 0;
	boundary_start_ = 0;
}

bool Particle::AdvanceAdditionalCell()
{
	auto terminate_particle = [this](bool open_escape, const char *reason)
	{
		if (open_escape)
		{
			RecordCxFate(HighEnergyCxFate::OpenEscape);
			++additional_cell_open_escape_events_;
			additional_cell_open_escape_weight_ += diagnosticEventWeight();
		}
		else
		{
			RecordCxFate(HighEnergyCxFate::NumericalLoss);
			++additional_cell_no_hit_loss_events_;
			additional_cell_no_hit_loss_weight_ += diagnosticEventWeight();
			if (additional_cell_no_hit_loss_events_ <= 16)
				std::cerr
					<< "Additional-cell geometry failure: species=" << name_
					<< " reason=" << reason
					<< " exit_tag=" << additional_cell_exit_tag_
					<< " x=" << X_[0] << ',' << X_[1]
					<< " v=" << V_[0] << ',' << V_[1] << ',' << V_[2]
					<< '\n';
		}
		in_additional_cell_ = false;
		additional_cell_exit_tag_ = 0;
		Weight_ = 0.;
		IfColl_ = 0;
		IfFlightOut_ = 7;
		Zone_ = 7;
		return false;
	};

	const double speed_rz = std::hypot(V_[0], V_[1]);
	if (!std::isfinite(speed_rz) || speed_rz <= 1.e-20)
		return terminate_particle(false, "invalid_rz_speed");
	const double direction_x = V_[0] / speed_rz;
	const double direction_y = V_[1] / speed_rz;

	double wall_distance = std::numeric_limits<double>::infinity();
	double wall_hit_x = 0.;
	double wall_hit_y = 0.;
	int wall_index = -1;
	std::vector<std::pair<double, int>> backside_crossings;
	for (int candidate = 0; candidate < Grid4.Wall_.Wall_num(); ++candidate)
	{
		const auto &wall = Grid4.Wall_.Segment(candidate);
		double candidate_distance = 0.;
		double candidate_x = 0.;
		double candidate_y = 0.;
		if (pointOnSegment(X_[0], X_[1],
						   wall[0], wall[1], wall[2], wall[3]))
		{
			candidate_x = X_[0];
			candidate_y = X_[1];
		}
		else if (!raySegmentIntersection(
					 X_[0], X_[1], direction_x, direction_y,
					 wall[0], wall[1], wall[2], wall[3],
					 candidate_distance, candidate_x, candidate_y))
		{
			continue;
		}
		const double inward_velocity =
			-V_[0] * Grid4.Wall_.Sin_Wall(candidate) +
			V_[1] * Grid4.Wall_.Cos_Wall(candidate);
		if (skipImmediateSurfaceRehit(
				last_reflection_surface_type_ == 11 &&
					candidate == last_reflection_surface_index_,
				candidate_distance, inward_velocity, speed_rz))
			continue;
		const double outward_velocity =
			V_[0] * Grid4.Wall_.Sin_Wall(candidate) -
			V_[1] * Grid4.Wall_.Cos_Wall(candidate);
		if (K_EireneWallSide == 2 && outward_velocity < 0.)
		{
			backside_crossings.emplace_back(candidate_distance, candidate);
			continue;
		}
		if (candidate_distance < wall_distance)
		{
			wall_distance = candidate_distance;
			wall_hit_x = candidate_x;
			wall_hit_y = candidate_y;
			wall_index = candidate;
		}
	}

	double target_distance = std::numeric_limits<double>::infinity();
	double target_hit_x = 0.;
	double target_hit_y = 0.;
	int target_index = -1;
	for (int candidate = 0; candidate < Grid4.Num_Target(); ++candidate)
	{
		if (Grid4.targetIndex(candidate, 0) < 0)
			continue;
		const double x0 = Grid4.Target(candidate, 0);
		const double y0 = Grid4.Target(candidate, 1);
		const double x1 = Grid4.Target(candidate, 2);
		const double y1 = Grid4.Target(candidate, 3);
		if (std::hypot(x1 - x0, y1 - y0) <= 1.e-14)
			continue;
		double candidate_distance = 0.;
		double candidate_x = 0.;
		double candidate_y = 0.;
		if (pointOnSegment(X_[0], X_[1], x0, y0, x1, y1))
		{
			candidate_x = X_[0];
			candidate_y = X_[1];
		}
		else if (!raySegmentIntersection(
					 X_[0], X_[1], direction_x, direction_y,
					 x0, y0, x1, y1,
					 candidate_distance, candidate_x, candidate_y))
		{
			continue;
		}
		const auto inward_tangent =
			Grid4.InwardTargetTangent(candidate);
		const double inward_velocity =
			-V_[0] * inward_tangent.second +
			V_[1] * inward_tangent.first;
		if (skipImmediateSurfaceRehit(
				last_reflection_surface_type_ == 1 &&
					candidate == last_reflection_surface_index_,
				candidate_distance, inward_velocity, speed_rz))
			continue;
		if (candidate_distance < target_distance)
		{
			target_distance = candidate_distance;
			target_hit_x = candidate_x;
			target_hit_y = candidate_y;
			target_index = candidate;
		}
	}

	double entry_distance = std::numeric_limits<double>::infinity();
	double entry_hit_x = 0.;
	double entry_hit_y = 0.;
	int entry_tri = -1;
	// A particle reflected at a wall or target that coincides with the mesh boundary starts
	// on (or within the wall/mesh mismatch of) a transparent boundary edge. The ray test below
	// rejects zero-distance intersections, so without this check the particle would miss the
	// adjacent triangle and fly collision-free across the plasma to a far boundary edge.
	for (const auto &edge : transparentBoundaryEdges())
	{
		if (!pointOnSegment(X_[0], X_[1], edge.x0, edge.y0, edge.x1, edge.y1, 1.e-3))
			continue;
		// first point along the ray that lies inside the adjacent triangle
		double inside_offset = -1.;
		for (double offset : {1.e-8, 1.e-7, 1.e-6, 1.e-5})
			if (Grid4.Ifingrid(edge.tri, X_[0] + offset * direction_x, X_[1] + offset * direction_y))
			{
				inside_offset = offset;
				break;
			}
		if (inside_offset < 0.)
			continue;
		entry_distance = inside_offset;
		entry_hit_x = X_[0] + inside_offset * direction_x;
		entry_hit_y = X_[1] + inside_offset * direction_y;
		entry_tri = edge.tri;
		break;
	}
	for (const auto &edge : transparentBoundaryEdges())
	{
		if (entry_tri >= 0 && entry_distance <= 1.e-5)
			break;
		double candidate_distance = 0.;
		double candidate_x = 0.;
		double candidate_y = 0.;
		if (!raySegmentIntersection(X_[0], X_[1], direction_x, direction_y,
									 edge.x0, edge.y0, edge.x1, edge.y1,
									 candidate_distance, candidate_x, candidate_y) ||
			candidate_distance >= entry_distance ||
			!rayEntersTriangle(edge.tri, candidate_x, candidate_y, direction_x, direction_y))
			continue;
		entry_distance = candidate_distance;
		entry_hit_x = candidate_x;
		entry_hit_y = candidate_y;
		entry_tri = edge.tri;
	}

	constexpr double intersection_tolerance = 1.e-10;
	const bool hit_target =
		target_index >= 0 &&
		target_distance <= wall_distance + intersection_tolerance &&
		target_distance <= entry_distance + intersection_tolerance;
	const bool hit_wall =
		!hit_target && wall_index >= 0 &&
		wall_distance <= entry_distance + intersection_tolerance;
	const bool hit_material = hit_target || hit_wall;
	const double distance =
		hit_target ? target_distance :
		hit_wall ? wall_distance :
				   entry_distance;
	if (!std::isfinite(distance) || (!hit_material && entry_tri < 0))
	{
		// A closed physical-wall polygon must intercept a ray launched from
		// its interior. No forward intersection outside that polygon is an
		// explicit computational-domain escape, not an unexplained geometry
		// loss.
		const bool outside_physical_wall =
			Grid4.Wall_.IfinWall(X_[0], X_[1]) == 0;
		return terminate_particle(
			outside_physical_wall,
			outside_physical_wall ? "open_domain_escape"
								  : "no_forward_intersection_inside_wall");
	}
	for (const auto &[crossing_distance, crossing_wall] : backside_crossings)
		if (crossing_distance <= distance + 1.e-10)
			RecordWallSideImpact(crossing_wall, 1);

	const double travel_time = distance / speed_rz;
	for (int component = 0; component < 3; ++component)
		X_old_[component] = X_[component];
	X_[0] = hit_target ? target_hit_x :
			hit_wall ? wall_hit_x :
					   entry_hit_x;
	X_[1] = hit_target ? target_hit_y :
			hit_wall ? wall_hit_y :
					   entry_hit_y;
	X_[2] += V_[2] * travel_time;
	RecordCutPlaneCrossing(true);
	for (int component = 0; component < 3; ++component)
		X_new_[component] = X_[component];
	dt_trace_ = travel_time;
	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	const double segment_length =
		std::isfinite(speed) ? speed * travel_time : distance;
	if (has_last_cx_)
		path_length_from_last_cx_m_ += segment_length;
	if (target_reemission_generation_ >= 0)
	{
		distance_since_target_emission_ += segment_length;
		time_since_target_emission_ += travel_time;
	}

	if (hit_material)
	{
		if (hit_target)
		{
			++additional_cell_target_events_;
			additional_cell_target_weight_ += diagnosticEventWeight();
			NeutralFluxStatistics(3, 1);
		}
		else
		{
			++additional_cell_wall_events_;
			additional_cell_wall_weight_ += diagnosticEventWeight();
			NeutralFluxStatistics(2, 1);
		}
		IfColl_ = 0;
		IfFlightOut_ = 7;
		boundary_start_ = 0;
		InterscePoint[0][0] = 0.;
		InterscePoint[0][1] = X_[0];
		InterscePoint[0][2] = X_[1];
		InterscePoint[0][3] = hit_target ? target_index : wall_index;
		InterscePoint[0][4] = hit_target ? 1 : 11;
		InterscePoint[0][5] = -1;
		Zone_ = 7;
		return true;
	}

	Tri_Index_ = entry_tri;
	if (!nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]))
		return terminate_particle(false, "reentry_nudge_failed");
	X_new_[0] = X_[0];
	X_new_[1] = X_[1];
	in_additional_cell_ = false;
	additional_cell_exit_tag_ = 0;
	IfColl_ = 0;
	IfFlightOut_ = 0;
	boundary_start_ = 0;
	synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
	++additional_cell_reentry_events_;
	additional_cell_reentry_weight_ += diagnosticEventWeight();
	return true;
}

/**
 * @brief 根据靶板的再循环粒子数，随机抽取下一个发射粒子的靶板编号
 * @param Counts 每块靶板上的再循环粒子数
 * @return int 抽中的靶板索引 (0, 1, 2, ...)
 */
namespace
{
	void buildCdf(const std::vector<double> &weights, std::vector<double> &cdf, double &sum)
	{
		cdf.resize(weights.size());
		sum = 0.;
		for (std::size_t i = 0; i < weights.size(); ++i)
		{
			if (weights[i] > 0.)
				sum += weights[i];
			cdf[i] = sum;
		}
	}

	int sampleCdf(const std::vector<double> &cdf, double sum)
	{
		if (cdf.empty() || sum <= 0.)
			return 0;
		const double r = Tools::Random() * sum;
		auto it = std::lower_bound(cdf.begin(), cdf.end(), r);
		if (it == cdf.end())
			return static_cast<int>(cdf.size() - 1);
		return static_cast<int>(it - cdf.begin());
	}
}

int Particle::sampleTargetPlate(const std::vector<double> &Counts)
{
	std::vector<double> cdf;
	double sum = 0.;
	buildCdf(Counts, cdf, sum);
	return sampleCdf(cdf, sum);
}

int Particle::sampleRecycledTarget()
{
	return sampleCdf(Recycled_cdf_, Recycled_source_sum_);
}

int Particle::sampleRecycledTarget(SourceStratum source)
{
	const int side =
		source == SourceStratum::IT ? 0 :
		source == SourceStratum::OT ? 1 :
		source == SourceStratum::MCW && WideGridMode ? 2 : -1;
	if (side < 0)
		return sampleRecycledTarget();
	return recycled_targets_by_side_[side][
		sampleCdf(recycled_cdf_by_target_side_[side],
				  recycled_source_sum_by_target_side_[side])];
}

double Particle::RecycledSourceSum()
{
	return Recycled_source_sum_;
}

double Particle::RecycledSourceSum(SourceStratum source) const
{
	if (source == SourceStratum::IT)
		return recycled_source_sum_by_target_side_[0];
	if (source == SourceStratum::OT)
		return recycled_source_sum_by_target_side_[1];
	if (source == SourceStratum::MCW && WideGridMode)
		return recycled_source_sum_by_target_side_[2];
	return Recycled_source_sum_;
}

double Particle::RecombinSourceSum()
{
	return Recombin_source_sum_;
}

int Particle::sampleRecombinCell()
{
	return sampleCdf(Recombin_cdf_, Recombin_source_sum_);
}

void Particle::RecycledCal(std::vector<double> &Recycled_counts)
{
	Recycled_counts_.clear();
	T_Init_.clear();
	for (int i = 0; i < Grid4.Num_Target(); i++)
	{
		Recycled_counts_.push_back(Recycled_counts[i]);
		T_Init_.push_back(this == &D2 && D2SurfaceTemperatureEV > 0.
			? D2SurfaceTemperatureEV : T_wall);
	}
	buildCdf(Recycled_counts_, Recycled_cdf_, Recycled_source_sum_);
	rebuildRecycledTargetSideCdfs();
}

void Particle::RecycledCal(std::vector<double> &Recycled_counts, std::vector<double> &T_Init)
{
	Recycled_counts_.clear();
	T_Init_.clear();
	for (int i = 0; i < Grid4.Num_Target(); i++)
	{
		Recycled_counts_.push_back(Recycled_counts[i]);
		T_Init_.push_back(T_Init[i]);
	}
	buildCdf(Recycled_counts_, Recycled_cdf_, Recycled_source_sum_);
	rebuildRecycledTargetSideCdfs();
}

void Particle::rebuildRecycledTargetSideCdfs()
{
	for (int side = 0; side < 3; ++side)
		recycled_targets_by_side_[side].clear();
	for (int target = 0; target < static_cast<int>(Recycled_counts_.size()); ++target)
	{
		const std::string side_name = TargetSideName(target);
		const int side = side_name == "IT" ? 0 : side_name == "OT" ? 1 : 2;
		recycled_targets_by_side_[side].push_back(target);
	}
	for (int side = 0; side < 3; ++side)
	{
		std::vector<double> counts;
		counts.reserve(recycled_targets_by_side_[side].size());
		for (int target : recycled_targets_by_side_[side])
			counts.push_back(Recycled_counts_[target]);
		buildCdf(counts, recycled_cdf_by_target_side_[side],
				 recycled_source_sum_by_target_side_[side]);
	}
}

void Particle::RecombinCal(std::vector<double> &Recombin_counts, std::vector<double> &T_Init)
{
	Recombin_counts_.clear();
	T_Init_.clear();
	for (int i = 0; i < N_poloidal * N_radial; i++)
	{
		Recombin_counts_.push_back(Recombin_counts[i]);
		T_Init_.push_back(T_Init[i]);
	}
	buildCdf(Recombin_counts_, Recombin_cdf_, Recombin_source_sum_);
}

void Particle::ParInit(vector<int> &K_collision, const std::vector<std::vector<int>> &Tri_B2)
{
	allocateStorage();
	num_trimesh_ = Tri_B2.size();
	Tri_Totalcs_.resize(num_trimesh_);
	Tri_CollProb_.resize(num_trimesh_);
	Tri_lambda_.resize(num_trimesh_);

	Tri_n_.resize(num_trimesh_);
	Tri_T_.resize(num_trimesh_);
	Tri_E_.resize(num_trimesh_);
	Tri_V_Grid_.resize(num_trimesh_);
	Tri_V_D_1_.resize(num_trimesh_);
	Tri_Num_V_D_1_.resize(num_trimesh_);
	Tri_Sum_n_.resize(num_trimesh_);
	Tri_Sum_E_.resize(num_trimesh_);
	Tri_Sum_V_.resize(num_trimesh_);
	Tri_Sum_V_D_1_.resize(num_trimesh_);
	Tri_NumPar_Grid_.resize(num_trimesh_);
	Tri_D2p_track_time_.assign(num_trimesh_, 0.0);
	Tri_D2p_DS_weight_.assign(num_trimesh_, {0.0, 0.0, 0.0});
	Tri_D2p_boundary_loss_weight_.assign(num_trimesh_, 0.0);
	cxProductSourceTri_.assign(num_trimesh_, 0.0);
	cxHighEnergyProductSourceTri_.assign(num_trimesh_, 0.0);
	cxFirstProductSourceTri_.assign(num_trimesh_, 0.0);
	cxSubsequentProductSourceTri_.assign(num_trimesh_, 0.0);
	cxFirstHighEnergyProductSourceTri_.assign(num_trimesh_, 0.0);
	cxSubsequentHighEnergyProductSourceTri_.assign(num_trimesh_, 0.0);

	for (int i = 0; i < num_trimesh_; i++)
	{
		Tri_n_[i].resize(MaxCharge_ + 1);
		Tri_T_[i].resize(MaxCharge_ + 1);
		Tri_E_[i].resize(MaxCharge_ + 1);
		Tri_Sum_n_[i].resize(MaxCharge_ + 1);
		Tri_Sum_E_[i].resize(MaxCharge_ + 1);
		Tri_Num_V_D_1_[i].resize(MaxCharge_ + 1);
		Tri_V_Grid_[i].resize(3);
		Tri_V_D_1_[i].resize(3);
		Tri_Sum_V_[i].resize(3);
		Tri_Sum_V_D_1_[i].resize(3);

		for (int j = 0; j < 3; j++)
		{
			Tri_V_Grid_[i][j].resize(MaxCharge_ + 1);
			Tri_V_D_1_[i][j].resize(MaxCharge_ + 1);
			Tri_Sum_V_[i][j].resize(MaxCharge_ + 1);
			Tri_Sum_V_D_1_[i][j].resize(MaxCharge_ + 1);
		}

		Tri_Totalcs_[i].resize(MaxCharge_ + 1);
		Tri_CollProb_[i].resize(MaxCharge_ + 1);
		Tri_lambda_[i].resize(MaxCharge_ + 1);

		Tri_B2_.push_back(std::vector<int>());
		if (Tri_B2[i][9] == -2)
		{
			Tri_B2_[i].push_back(-1);
			Tri_B2_[i].push_back(-1);
		}
		else
		{
			Tri_B2_[i].push_back(Tri_B2[i][9]);
			Tri_B2_[i].push_back(Tri_B2[i][10]);
		}
	}
	/*ofstream out_temp("doc/neigh.txt");
	for (int i = 0; i < num_trimesh_; i++)
	{
		out_temp << i << "\t" << Tri_B2_[i][0] << "\t" << Tri_B2_[i][1] << endl;
	}
	out_temp.close();*/

	const size_t charge_states = static_cast<size_t>(MaxCharge_ + 1);
	CoreCollProb_.reserve(charge_states);
	CoreTotalcs_.reserve(charge_states);
	Ion_.reserve(charge_states);
	Rec_.reserve(charge_states);
	CX_.reserve(charge_states);

	for (int i = 0; i < MaxCharge_ + 1; i++)
	{
		CoreCollProb_.push_back(0);
		CoreTotalcs_.push_back(0);

		Ion_.emplace_back();
		Rec_.emplace_back();
		CX_.emplace_back();
		Ion_[i].initialize(1, num_trimesh_);
		Rec_[i].initialize(1, num_trimesh_);
		CX_[i].initialize(2, num_trimesh_);
	}

	if (this == &H2 || this == &D2 || this == &T2 || this == &H || this == &D || this == &T)
	{
		R_with_H_.emplace_back();
		R_with_H2_.emplace_back();
		CX_DT_.emplace_back();

		CX_DT_[0].initialize(2, num_trimesh_);
		R_with_H_[0].initialize(3, num_trimesh_);
		R_with_H2_[0].initialize(3, num_trimesh_);
	}

	if (this == &H2 || this == &D2 || this == &T2)
	{
		Ela_.emplace_back();
		MAR_.emplace_back();
		Diss1_.emplace_back();
		Diss2_.emplace_back();
		Diss3_.emplace_back();

		Ela_[0].initialize(2, num_trimesh_);
		MAR_[0].initialize(1, num_trimesh_);
		Diss1_[0].initialize(1, num_trimesh_);
		Diss2_[0].initialize(1, num_trimesh_);
		Diss3_[0].initialize(1, num_trimesh_);
		Ela_DT_.emplace_back();
		Ela_DT_[0].initialize(2, num_trimesh_);

		DS_.resize(2);
		DS_[1].emplace_back();
		DS_[1].emplace_back();
		DS_[1].emplace_back();
		DS_[1].emplace_back();
		DS_[1][0].initialize(1, num_trimesh_);
		DS_[1][1].initialize(1, num_trimesh_);
		DS_[1][2].initialize(1, num_trimesh_);
		DS_[1][3].initialize(1, num_trimesh_);
	}
	if (K_Methane)
	{
		DS_.resize(2);
		DS_[1].resize(4);
		DS_[1][0].initialize(1, num_trimesh_);
		DS_[1][1].initialize(1, num_trimesh_);
		DS_[1][2].initialize(1, num_trimesh_);
		DS_[1][3].initialize(1, num_trimesh_);
	}

	AlltoWall_.push_back(WallEro());
	CXtoWall_.push_back(WallEro());
	RectoWall_.push_back(WallEro());
	AlltoWall_.begin()->WallEroInit(Grid1.Wall_num(), N_poloidal, N_radial);
	CXtoWall_.begin()->WallEroInit(Grid1.Wall_num(), N_poloidal, N_radial);
	RectoWall_.begin()->WallEroInit(Grid1.Wall_num(), N_poloidal, N_radial);

	AlltoTarget_.push_back(WallEro());
	CXtoTarget_.push_back(WallEro());
	RectoTarget_.push_back(WallEro());
	AlltoTarget_.begin()->WallEroInit(TargetCount(), N_poloidal, N_radial);
	CXtoTarget_.begin()->WallEroInit(TargetCount(), N_poloidal, N_radial);
	RectoTarget_.begin()->WallEroInit(TargetCount(), N_poloidal, N_radial);

	AlltoPlasmaBoundary_.push_back(WallEro());
	CXtoPlasmaBoundary_.push_back(WallEro());
	RectoPlasmaBoundary_.push_back(WallEro());
	AlltoPlasmaBoundary_.begin()->WallEroInit(Grid1.PLasma_Grid_Boundry_num(), N_poloidal, N_radial);
	CXtoPlasmaBoundary_.begin()->WallEroInit(Grid1.PLasma_Grid_Boundry_num(), N_poloidal, N_radial);
	RectoPlasmaBoundary_.begin()->WallEroInit(Grid1.PLasma_Grid_Boundry_num(), N_poloidal, N_radial);
}

void Particle::Init(int k, int z, double scattering_cosine)
{
	double vel = 0.;
	const double molecular_surface_temperature =
		this == &D2 && D2SurfaceTemperatureEV > 0. ? D2SurfaceTemperatureEV : T_wall;
	double deltaX, deltaY, deltaL, cosCX, sinCX;
	bool record_source_launch = false;
	bool thermal_surface_emission = false;
	bool prescribed_reflection_speed = false;
	int target_launch_index = -1;
	double target_launch_position_fraction = 0.5;
	int surface_reemission_type = -1;
	int surface_reemission_index = -1;
	double surface_reemission_tangent_cos = 0.;
	double surface_reemission_tangent_sin = 0.;
	if (k == 1)
	{
		target_reemission_generation_ = 0;
		distance_since_target_emission_ = 0.;
		time_since_target_emission_ = 0.;
		last_reflection_surface_type_ = 1;
		last_reflection_surface_index_ = z;
		reflection_generation_ = 0;
	}
	else if (k == 4 || k == 5 || k == 8)
	{
		target_reemission_generation_ = -1;
		distance_since_target_emission_ = 0.;
		time_since_target_emission_ = 0.;
		last_reflection_surface_type_ = -1;
		last_reflection_surface_index_ = -1;
		reflection_generation_ = -1;
	}
	if (k != 3 || InterscePoint[0][4] != 11)
	{
		in_additional_cell_ = false;
		additional_cell_exit_tag_ = 0;
	}
	if (k != 3 && k != 6 && k != 7)
		D2p_origin_channel_ = 0;
	auto speedFromEnergy = [this](double energy_eV)
	{
		return std::sqrt(2.0 * qe * std::max(0.0, energy_eV) / mass_);
	};
	if (k == 1 || k == 4 || k == 5 || k == 8)
	{
		split_depth_ = 0;
		importance_region_ = -1;
		ww_importance_ = 0.;
		ww_region_ = -1;
	}
	if (k == 1) // neutral particle from recycling
	{
		fate_[0] = 2;
		sourcePar_[0] = 1;
		Charge_ = 0;
		ChargeTag_ = 0;
		boundary_start_ = 0;
		target_launch_index = z;
		target_launch_position_fraction =
			Tools::SampleAxisymmetricSurfaceFraction(
				Grid4.Target(z, 0), Grid4.Target(z, 2), Tools::Random());
		X_[0] = Grid4.Target(z, 0) + target_launch_position_fraction *
			(Grid4.Target(z, 2) - Grid4.Target(z, 0));
		X_[1] = Grid4.Target(z, 1) + target_launch_position_fraction *
			(Grid4.Target(z, 3) - Grid4.Target(z, 1));
		X_[2] = 0;

		// IT/OT must be checked against the final SOLPS/EIRENE target-side
		// geometry. If reversed, only these two labels need to be swapped.
		// Wide-grid wall faces recycle as the MCW stratum.
		{
			const std::string side = TargetSideName(z);
			source_stratum_ = side == "IT" ? SourceStratum::IT
							: side == "OT" ? SourceStratum::OT
										   : SourceStratum::MCW;
			Tri_Index_ = Grid4.targetIndex(z, 0);
		}
		primary_source_stratum_ = source_stratum_;
		if (!nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]))
			throw std::runtime_error(
				"Cannot place target recycling source inside plasma triangle");
		synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
		if (XY_[0] < 0 || XY_[1] < 0)
			throw std::runtime_error(
				"Target recycling triangle has no valid B2 mapping");
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		const auto target_tangent = Grid4.InwardTargetTangent(z);
		const double target_cos = target_tangent.first;
		const double target_sin = target_tangent.second;

		if (this == &H || this == &D || this == &T)
		{
			if (this == &D && K_DWTrimReflection == 1 && K_Wallelement == 1)
			{
				Tools::IncidentFluxSample incident;
				double reference_direction[3] = {
					B[XY_[0]][XY_[1]][0],
					B[XY_[0]][XY_[1]][1],
					B[XY_[0]][XY_[1]][2]};
				if (DTargetIncidentModel == 1)
				{
					Tools::IncidentFluxSample best_incident;
					double best_probability = -1.;
					bool accepted = false;
					for (int attempt = 0; attempt < DTargetIncidentSamples; ++attempt)
					{
						incident = SampleDTargetIncidentFlux(
							z, Tools::Random(), Tools::Random(), Tools::Random());
						const double probability =
							DTargetFastReflectionProbability(incident, z);
						if (probability > best_probability)
						{
							best_probability = probability;
							best_incident = incident;
						}
						if (Tools::Random() <= probability)
						{
							accepted = true;
							break;
						}
					}
					if (!accepted)
						incident = best_incident;
					for (int component = 0; component < 3; ++component)
						reference_direction[component] = incident.velocity[component];
				}
				else if (DTargetIncidentModel == 2)
				{
					incident.energy_eV = EireneTargetIncidentEnergy(z);
					incident.angle_deg = 0.;
					reference_direction[0] = target_sin;
					reference_direction[1] = -target_cos;
					reference_direction[2] = 0.;
				}
				else
				{
					incident.energy_eV = Ei_Dion[z];
					incident.angle_deg = DTargetIncidentAngle[z];
				}
				const DWReflectionSample sample = DSurfaceTrimFor(1, z).Sample(
					incident.energy_eV, incident.angle_deg,
					Tools::Random(), Tools::Random(), Tools::Random(), 2. * T_wall);
				Tn_ = (2.0 / 3.0) * sample.energy_eV;
				vel = speedFromEnergy(sample.energy_eV);
				prescribed_reflection_speed = true;
				setDWTrimDirection(V_, sample, target_cos, target_sin, reference_direction);
			}
			else
			{
				Tn_ = T_Init_[z];
				Tools::calculateReflectionVelocity(
					V_, target_cos, target_sin, 0);
			}
		}
		else if (this == &H2 || this == &D2 || this == &T2)
		{
			Tn_ = molecular_surface_temperature;
			Tools::calculateReflectionVelocity(V_, target_cos, target_sin, 0);
			thermal_surface_emission = true;
		}
		// Tools::AdjustIncidentVelocity(V_, B[XY_[0]][XY_[1]][0], B[XY_[0]][XY_[1]][1], B[XY_[0]][XY_[1]][2], Grid4.Cos_Target(z), Grid4.Cos_Target(z));
		if (thermal_surface_emission)
			vel = Tools::MaxwellianFluxSpeed(Tn_, mass_);
		else if (!prescribed_reflection_speed)
		{
			if (K_Maxwell == 1)
				vel = Tools::Maxwell(Tn_, mass_);
			else if (K_Maxwell == 2)
				vel = sqrt((3.0 * qe * Tn_) / mass_);
		}

		if (K_test1)
		{
			std::cout << Weight_Target_ << endl;
		}
		Weight_ = Weight_Target_;
		NumPar_now = NumPar_Target_;
		record_source_launch = true;
	}
	else if (k == 2) // neutral particle after CX for D or T
	{
		/*m_A for Ion, m_B for Neutral, R is the same
		unit vector with a random direction			*/
		double V_ion[3], V_temp[3], m_A, m_B, Modules;
		if (this == &H)
		{
			m_A = Hmass;
			for (int i = 0; i < 3; i++)
				V_ion[i] = V_H_1_now[i];
		}
		else if (this == &D || this == &D2)
		{
			m_A = Dmass;
			for (int i = 0; i < 3; i++)
				V_ion[i] = V_D_1_now[i];
		}
		else if (this == &T || this == &T2)
		{
			m_A = Tmass;
			for (int i = 0; i < 3; i++)
				V_ion[i] = V_T_1_now[i];
		}
		m_B = mass_;
		if (Charge_ == 0)
			for (int i = 0; i < 3; i++)
				V_temp[i] = V_[i];
		else // if the calculate is needful
		{
			pause();
			const double Rand_temp1 = isotropicPolarAngle();
			const double Rand_temp2 = 2.0 * pi * Tools::Random();
			double V_temp1[3], V_temp2[3];
			V_temp1[0] = sin(Rand_temp1) * sin(Rand_temp2);
			V_temp1[1] = sin(Rand_temp1) * cos(Rand_temp2);
			V_temp1[2] = cos(Rand_temp1);
			V_temp2[0] = V_temp1[1] * B[XY_[0]][XY_[1]][2] - V_temp1[2] * B[XY_[0]][XY_[1]][1];
			V_temp2[1] = V_temp1[2] * B[XY_[0]][XY_[1]][0] - V_temp1[0] * B[XY_[0]][XY_[1]][2];
			V_temp2[2] = V_temp1[0] * B[XY_[0]][XY_[1]][1] - V_temp1[1] * B[XY_[0]][XY_[1]][0];
			double Module = sqrt(Tools::sqr(V_temp2[0]) + Tools::sqr(V_temp2[1]) + Tools::sqr(V_temp2[2]));
			V_temp[0] = V_Charge_[0] + V_Charge_[7] * V_temp2[0] / Module; // * erx[XY_[0]][XY_[1]];
			V_temp[1] = V_Charge_[1] + V_Charge_[7] * V_temp2[1] / Module; // * ery[XY_[0]][XY_[1]];
			V_temp[2] = V_Charge_[2] + V_Charge_[7] * V_temp2[2] / Module;
		}
		const double incoming_relative[3] = {
			V_temp[0] - V_ion[0],
			V_temp[1] - V_ion[1],
			V_temp[2] - V_ion[2]};
		Modules = sqrt(Tools::sqr(incoming_relative[0]) +
					   Tools::sqr(incoming_relative[1]) +
					   Tools::sqr(incoming_relative[2]));
		double outgoing_relative[3] = {0., 0., 0.};
		if (Modules > 1.e-20)
		{
			const double incoming_direction[3] = {
				incoming_relative[0] / Modules,
				incoming_relative[1] / Modules,
				incoming_relative[2] / Modules};
			const double cosine = scattering_cosine >= -1. && scattering_cosine <= 1.
								  ? scattering_cosine
								  : 2. * Tools::Random() - 1.;
			const double sine = std::sqrt(std::max(0., 1. - cosine * cosine));
			const double azimuth = 2. * pi * Tools::Random();
			const double reference[3] = {
				std::abs(incoming_direction[2]) < 0.9 ? 0. : 1.,
				0.,
				std::abs(incoming_direction[2]) < 0.9 ? 1. : 0.};
			double perpendicular1[3] = {
				incoming_direction[1] * reference[2] - incoming_direction[2] * reference[1],
				incoming_direction[2] * reference[0] - incoming_direction[0] * reference[2],
				incoming_direction[0] * reference[1] - incoming_direction[1] * reference[0]};
			const double perpendicular_length = std::sqrt(
				Tools::sqr(perpendicular1[0]) + Tools::sqr(perpendicular1[1]) +
				Tools::sqr(perpendicular1[2]));
			for (double &component : perpendicular1)
				component /= perpendicular_length;
			const double perpendicular2[3] = {
				incoming_direction[1] * perpendicular1[2] - incoming_direction[2] * perpendicular1[1],
				incoming_direction[2] * perpendicular1[0] - incoming_direction[0] * perpendicular1[2],
				incoming_direction[0] * perpendicular1[1] - incoming_direction[1] * perpendicular1[0]};
			for (int component = 0; component < 3; ++component)
				outgoing_relative[component] = Modules *
					(cosine * incoming_direction[component] +
					 sine * (std::cos(azimuth) * perpendicular1[component] +
							 std::sin(azimuth) * perpendicular2[component]));
		}

		// z = 1 for neutral B, z = 2 for ion A.
		for (int component = 0; component < 3; ++component)
		{
			const double center_of_mass =
				(m_A * V_ion[component] + m_B * V_temp[component]) / (m_A + m_B);
			V_1[component] = center_of_mass + m_A / (m_A + m_B) * outgoing_relative[component];
			V_2[component] = center_of_mass - m_B / (m_A + m_B) * outgoing_relative[component];
		}
		if (K_test3)
		{
			std::cout << "2V of neu: " << V_1[0] << ", " << V_1[1] << ", " << V_1[2] << " T:"
					  << 1. / 2. * m_B * (Tools::sqr(V_1[0]) + Tools::sqr(V_1[1]) + Tools::sqr(V_1[2])) / qe << endl;
			std::cout << "2V of ion: " << V_2[0] << ", " << V_2[1] << ", " << V_2[2] << " T:"
					  << 1. / 2. * m_A * (Tools::sqr(V_2[0]) + Tools::sqr(V_2[1]) + Tools::sqr(V_2[2])) / qe << endl;
		}
		if (z == 1)
		{
			for (int i = 0; i < 3; i++)
				V_[i] = V_1[i];
		}
		if (z == 2)
		{
			for (int i = 0; i < 3; i++)
				V_[i] = V_2[i];
		}
		// setfate(0, "rec", "D");
		vel = 1.;
	}
	else if (k == 3) // neutral particle from Wall, z = 1 for
	{
		surface_reemission_type = static_cast<int>(InterscePoint[0][4]);
		surface_reemission_index = static_cast<int>(InterscePoint[0][3]);
		recordSurfaceInteractionForLineage(
			surface_reemission_type, surface_reemission_index);
		if (surface_reemission_type == 1 &&
			(this == &H2 || this == &D2 || this == &T2))
		{
			if (target_reemission_generation_ < 0 || fate_[0] != 15)
				target_reemission_generation_ = 0;
			else
				++target_reemission_generation_;
			distance_since_target_emission_ = 0.;
			time_since_target_emission_ = 0.;
		}
		if (surface_reemission_type == 11)
		{
			surface_reemission_tangent_cos =
				Grid4.Wall_.Cos_Wall(surface_reemission_index);
			surface_reemission_tangent_sin =
				Grid4.Wall_.Sin_Wall(surface_reemission_index);
		}
		else if (surface_reemission_type == 1)
		{
			const auto tangent =
				Grid4.InwardTargetTangent(surface_reemission_index);
			surface_reemission_tangent_cos = tangent.first;
			surface_reemission_tangent_sin = tangent.second;
		}
		const bool use_dw_trim =
			K_DWTrimReflection == 1 && this == &D && K_Wallelement == 1 && z == 0;
		auto apply_dw_trim_velocity = [this, &speedFromEnergy, &surface_reemission_type,
									   &surface_reemission_index](double wall_cos, double wall_sin,
															   double incident_angle_deg,
															   double &speed)
		{
			const DWReflectionSample sample =
				DSurfaceTrimFor(surface_reemission_type, surface_reemission_index)
					.Sample(1.5 * Tn_, incident_angle_deg,
								Tools::Random(), Tools::Random(), Tools::Random(),
								2. * T_wall);
			Tn_ = (2.0 / 3.0) * sample.energy_eV;
			speed = speedFromEnergy(sample.energy_eV);
			const double incident_direction[3] = {V_[0], V_[1], V_[2]};
			setDWTrimDirection(V_, sample, wall_cos, wall_sin, incident_direction, true);
		};

		if (InterscePoint[0][4] == 11)
		{
			source_stratum_ = SourceStratum::MCW;
			record_source_launch = true;
		}
		else if (InterscePoint[0][4] == 1)
		{
			const int target_index = static_cast<int>(InterscePoint[0][3]);
			const std::string side = TargetSideName(target_index);
			source_stratum_ = side == "IT" ? SourceStratum::IT
							: side == "OT" ? SourceStratum::OT
										   : SourceStratum::MCW;
			// This counts a launched/re-emitted surface event, not a source-term
			// contribution. IT/OT follows the same target-index split as k == 1.
			record_source_launch = true;
		}
		if (MeshMode == 1)
		{
			if (K_Wallelement == 1)
			{
				if (this == &D)
				{
					if (!use_dw_trim)
						Tn_ = Tn_ * D_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / D_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				}
				else if (this == &H)
					Tn_ = Tn_ * H_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / H_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				else if (this == &T)
					Tn_ = Tn_ * T_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / T_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				else if ((this == &H2 || this == &D2 || this == &T2) && z == 1)
					Tn_ = molecular_surface_temperature;
			}
			else if (K_Wallelement == 2)
			{
				if (this == &D)
					Tn_ = Tn_ * D_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / D_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				else if (this == &H)
					Tn_ = Tn_ * H_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / H_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				else if (this == &T)
					Tn_ = Tn_ * T_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3])) / T_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle((int)InterscePoint[0][3]));
				else if ((this == &H2 || this == &D2 || this == &T2) && z == 1)
					Tn_ = molecular_surface_temperature;
			}
			X_[0] = InterscePoint[0][1];
			X_[1] = InterscePoint[0][2];
			X_[2] = 0;

			if (InterscePoint[0][4] == 11)
			{
				XY_[0] = -1;
				XY_[1] = -1;
				Zone_ = 6;
			}

			if (z == 0) // reflect of neutral particle
			{
				if (InterscePoint[0][4] == 11) // wall
				{
					const double wall_cos = Grid4.Wall_.Cos_Wall((int)InterscePoint[0][3]);
					const double wall_sin = Grid4.Wall_.Sin_Wall((int)InterscePoint[0][3]);
					if (use_dw_trim)
					{
						apply_dw_trim_velocity(wall_cos, wall_sin, CalAngle((int)InterscePoint[0][3]), vel);
						prescribed_reflection_speed = true;
					}
					else
						Tools::calculateReflectionVelocity(V_, wall_cos, wall_sin, 1);
				}
				else if (InterscePoint[0][4] == 1) // target
				{
					const auto target_tangent = Grid4.InwardTargetTangent(
						static_cast<int>(InterscePoint[0][3]));
					const double wall_cos = target_tangent.first;
					const double wall_sin = target_tangent.second;
					if (use_dw_trim)
					{
						apply_dw_trim_velocity(wall_cos, wall_sin, CalAngle((int)InterscePoint[0][3]), vel);
						prescribed_reflection_speed = true;
					}
					else
						Tools::calculateReflectionVelocity(V_, wall_cos, wall_sin, 1);
				}
				else
				{
					std::cout << "where is the reflect point???" << endl;
					pause();
				}
			}
			if (z == 1) // thermalrelease of neutral particle
			{
				thermal_surface_emission = true;
				if (InterscePoint[0][4] == 11) // wall
				{
					Tools::calculateReflectionVelocity(V_, Grid4.Wall_.Cos_Wall((int)InterscePoint[0][3]), Grid4.Wall_.Sin_Wall((int)InterscePoint[0][3]), 0);
				}
				else if (InterscePoint[0][4] == 1) // target
				{
					const auto target_tangent = Grid4.InwardTargetTangent(
						static_cast<int>(InterscePoint[0][3]));
					Tools::calculateReflectionVelocity(
						V_, target_tangent.first, target_tangent.second, 0);
				}
				else
				{
					std::cout << "where is the reflect point???" << endl;
					pause();
				}

				//  std::cout << Charge_ << '\t' << ChargeTag_ << endl;
				ChargeTag_ = 0;
				std::cout << V_[0] << "\t" << V_[1] << "\t" << V_[2] << endl;
			}
			if (z == 2 || Charge_ > 0)
			{
				const auto target_tangent = Grid4.InwardTargetTangent(
					static_cast<int>(InterscePoint[0][3]));
				Tools::calculateReflectionVelocity(
					V_, target_tangent.first, target_tangent.second, 0);
				ChargeTag_ = 0;
			}
		}
		else if (MeshMode == 3)
		{
			double Cos_temp = 0.;
			double Sin_temp = 0.;
			if (InterscePoint[0][4] == 11)
			{
				Cos_temp = Grid4.Wall_.Cos_Wall((int)InterscePoint[0][3]);
				Sin_temp = Grid4.Wall_.Sin_Wall((int)InterscePoint[0][3]);
			}
			else if (InterscePoint[0][4] == 1)
			{
				const auto target_tangent = Grid4.InwardTargetTangent(
					static_cast<int>(InterscePoint[0][3]));
				Cos_temp = target_tangent.first;
				Sin_temp = target_tangent.second;
			}
			else
			{
				Cos_temp = Grid4.Cos_trimesh(Tri_Index_, (int)InterscePoint[0][5]);
				Sin_temp = Grid4.Sin_trimesh(Tri_Index_, (int)InterscePoint[0][5]);
			}
			// std::cout << "test Cos: " << Tri_Index_ << "\t" << (int)InterscePoint[0][5] << endl;
			if (K_Wallelement == 1)
			{
				if (this == &D)
				{
					if (!use_dw_trim)
						Tn_ = Tn_ * D_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / D_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				}
				else if (this == &H)
					Tn_ = Tn_ * H_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / H_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				else if (this == &T)
					Tn_ = Tn_ * T_W.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / T_W.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				else if ((this == &H2 || this == &D2 || this == &T2) && z == 1)
					Tn_ = molecular_surface_temperature;
			}
			else if (K_Wallelement == 2)
			{
				if (this == &D)
					Tn_ = Tn_ * D_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / D_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				else if (this == &H)
					Tn_ = Tn_ * H_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / H_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				else if (this == &T)
					Tn_ = Tn_ * T_C.E_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp)) / T_C.n_RefCoeff(K_Reflect, 1.5 * Tn_, CalAngle(Sin_temp, Cos_temp));
				else if ((this == &H2 || this == &D2 || this == &T2) && z == 1)
					Tn_ = molecular_surface_temperature;
			}
			X_[0] = InterscePoint[0][1];
			X_[1] = InterscePoint[0][2];
			X_[2] = 0;

			if (InterscePoint[0][4] == 11)
				Zone_ = 6;
			if (InterscePoint[0][4] == 1)
				Zone_ = WideGridMode
					? zoneFromB2Index(Grid4.wide_target(static_cast<int>(InterscePoint[0][3])).inner_cell, 0)
					: (InterscePoint[0][3] < N_radial ? 4 : 5);

			if (z == 0) // reflect of neutral particle
			{
				if (InterscePoint[0][4] == 11 || InterscePoint[0][4] == 1)
				{
					if (use_dw_trim)
					{
						apply_dw_trim_velocity(Cos_temp, Sin_temp, CalAngle(Sin_temp, Cos_temp), vel);
						prescribed_reflection_speed = true;
					}
					else
						Tools::calculateReflectionVelocity(V_, Cos_temp, Sin_temp, 1);
				}
				else
				{
					std::cout << "where is the reflect point???" << endl;
					pause();
				}
			}
			if (z == 1) // thermalrelease of neutral particle
			{
				thermal_surface_emission = true;
				if (InterscePoint[0][4] == 11 || InterscePoint[0][4] == 1)
				{
					Tools::calculateReflectionVelocity(V_, Cos_temp, Sin_temp, 0);
				}
				else
				{
					std::cout << "where is the reflect point???" << endl;
					pause();
				}
				//  std::cout << Charge_ << '\t' << ChargeTag_ << endl;
				ChargeTag_ = 0;
				// std::cout << V_[0] << "\t" << V_[1] << "\t" << V_[2] << endl;
			}
			if (z == 2 || Charge_ > 0)
			{
				Tools::calculateReflectionVelocity(V_, Cos_temp, Sin_temp, 1);
				ChargeTag_ = 0;
				exit(0);
			}
		}

		Charge_ = 0;
		InterscePoint[0][0] = -1;
		InterscePoint[0][1] = -100;
		InterscePoint[0][2] = -100;
		InterscePoint[0][3] = -1;
		InterscePoint[0][4] = -1;
		InterscePoint[0][5] = -1;

		/*std::cout << "After reflect:" << endl;
		std::cout << name() << ',' << Charge() << ',' << fatename(fate(0)) << ',' << sourcename(0) << endl;
		std::cout << "X," << X(0) << ',' << X(1) << ';' << X_new(0) << ',' << X_new(1) << endl;
		std::cout << "V," << V(0) << ',' << V(1) << endl;
		std::cout << endl;*/

		// std::cout << z << '\t' << X_[0] << '\t' << X_[1] << '\t' << X_[2] <<
		// '\t'; std::cout << '\t' << name_ << '\t' << Charge_ << '\t' << V_[0] <<
		// '\t' << V_[1] << '\t' << V_[2] << endl;
		if (thermal_surface_emission)
			vel = Tools::MaxwellianFluxSpeed(Tn_, mass_);
		else if (!prescribed_reflection_speed)
		{
			if (K_Maxwell == 1)
				vel = Tools::Maxwell(Tn_, mass_);
			else if (K_Maxwell == 2)
				vel = sqrt((3.0 * qe * Tn_) / mass_);
		}
		// std::cout << name_ + ": " << Tn_ << " " << V_[0] << "," << V_[1] << "," << V_[2] << endl;
		// SetsourceWall(InterscePoint[0]);
		// std::cout << Tn_ << endl;
	}
	else if (k == 4) // neutral particle from Recombination
	{
		source_stratum_ = SourceStratum::Recombination;
		primary_source_stratum_ = source_stratum_;
		record_source_launch = true;
		Charge_ = 0;
		fate_[0] = 4;
		sourcePar_[0] = 12;
		double Vtheta = 2 * pi * Tools::Random();
		double Vphi = isotropicPolarAngle();

		/*VtoVcharge();
		VchargetoV();*/
		if (MeshMode == 3)
		{
			int a = Tri_B2_[z][0];
			int b = Tri_B2_[z][1];
			Tn_ = Ti[a][b];
			if (K_Maxwell == 1)
				vel = Tools::Maxwell(Tn_, mass_);
			else if (K_Maxwell == 2)
				vel = sqrt((3.0 * qe * Tn_) / mass_);
			Tri_Index_ = z;
			Weight_ = Weight_Grid_[a][b];
			NumPar_now = Tri_NumPar_Grid_[z];
			// std::cout << "Weight: " << Weight_ << endl;
			samplePointInTriangle(z, X_[0], X_[1]);
			X_[2] = 0;
			XY_[0] = a;
			XY_[1] = b;
			Zone_ = zoneFromB2Index(a, b);

			Rec_[1].n_Add(Tri_Index_, collisionStatWeight());
			Rec_[1].n_Add(XY_, collisionStatWeight());
			if (this == &D)
			{
				V_[0] = sin(Vphi) * cos(Vtheta) + ua_D_1[a][b] * B[a][b][0] / vel;
				V_[1] = sin(Vphi) * sin(Vtheta) + ua_D_1[a][b] * B[a][b][1] / vel;
				V_[2] = cos(Vphi) + ua_D_1[a][b] * B[a][b][2] / vel;
				Rec_[1].Mu_Add(Tri_Index_, -mass_ * ua_D_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(Tri_Index_, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_D_1[a][b] * ua_D_1[a][b]) * collisionStatWeight());
				Rec_[1].Mu_Add(XY_, -mass_ * ua_D_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(XY_, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_D_1[a][b] * ua_D_1[a][b]) * collisionStatWeight());
			}
			else if (this == &T)
			{
				V_[0] = sin(Vphi) * cos(Vtheta) + ua_T_1[a][b] * B[a][b][0] / vel;
				V_[1] = sin(Vphi) * sin(Vtheta) + ua_T_1[a][b] * B[a][b][1] / vel;
				V_[2] = cos(Vphi) + ua_T_1[a][b] * B[a][b][2] / vel;
				Rec_[1].Mu_Add(Tri_Index_, -mass_ * ua_T_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(Tri_Index_, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_T_1[a][b] * ua_T_1[a][b]) * collisionStatWeight());
				Rec_[1].Mu_Add(XY_, -mass_ * ua_T_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(XY_, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_T_1[a][b] * ua_T_1[a][b]) * collisionStatWeight());
			}
			if (K_DT)
			{
				if (this == &D)
				{
					if (K_database_Pra == 1)
					{
						Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
						Rec_[1].Pra_Add(XY_, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
					}
					if (K_database_Pra == 2)
					{
						Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
						Rec_[1].Pra_Add(XY_, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
					}
				}
				if (this == &T)
				{
					if (K_database_Pra == 1)
					{
						Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_T_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
						Rec_[1].Pra_Add(XY_, ne[a][b] * n_T_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
					}
					if (K_database_Pra == 2)
					{
						Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_T_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
						Rec_[1].Pra_Add(XY_, ne[a][b] * n_T_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
					}
				}
			}
			else
			{
				if (K_database_Pra == 1)
				{
					Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
					Rec_[1].Pra_Add(XY_, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
				}
				if (K_database_Pra == 2)
				{
					Rec_[1].Pra_Add(Tri_Index_, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
					Rec_[1].Pra_Add(XY_, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
				}
			}
		}
		else
		{
			int a = z / N_radial;
			int b = z % N_radial;
			Tn_ = Ti[a][b];
			if (K_Maxwell == 1)
				vel = Tools::Maxwell(Tn_, mass_);
			else if (K_Maxwell == 2)
				vel = sqrt((3.0 * qe * Tn_) / mass_);
			Weight_ = Weight_Grid_[a][b];
			NumPar_now = NumPar_Grid_[a][b];
			X_[0] = (Grid[a][b][0] + Grid[a][b][1] + Grid[a][b][2] + Grid[a][b][3]) / 4.;
			X_[1] = (Grid[a][b][4] + Grid[a][b][5] + Grid[a][b][6] + Grid[a][b][7]) / 4.;
			X_[2] = 0;
			XY_[0] = a;
			XY_[1] = b;

			if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
				Zone_ = 3;
			else if (XY_[0] <= 24)
				Zone_ = 4;
			else if (XY_[0] <= 72)
				Zone_ = 2;
			else
				Zone_ = 5;

			int Index[2] = {a, b};
			Rec_[1].n_Add(Index, collisionStatWeight());
			if (this == &D)
			{
				V_[0] = sin(Vphi) * cos(Vtheta) + ua_D_1[a][b] * B[a][b][0] / vel;
				V_[1] = sin(Vphi) * sin(Vtheta) + ua_D_1[a][b] * B[a][b][1] / vel;
				V_[2] = cos(Vphi) + ua_D_1[a][b] * B[a][b][2] / vel;
				Rec_[1].Mu_Add(Index, -mass_ * ua_D_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(Index, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_D_1[a][b] * ua_D_1[a][b]) * collisionStatWeight());
			}
			else if (this == &T)
			{
				V_[0] = sin(Vphi) * cos(Vtheta) + ua_T_1[a][b] * B[a][b][0] / vel;
				V_[1] = sin(Vphi) * sin(Vtheta) + ua_T_1[a][b] * B[a][b][1] / vel;
				V_[2] = cos(Vphi) + ua_T_1[a][b] * B[a][b][2] / vel;
				Rec_[1].Mu_Add(Index, -mass_ * ua_T_1[a][b] * collisionStatWeight());
				Rec_[1].E_Add(Index, -(3. / 2 * Ti[a][b] * qe + 1.0 / 2 * mass_ * ua_T_1[a][b] * ua_T_1[a][b]) * collisionStatWeight());
			}
			if (K_DT)
			{
				if (this == &D)
				{
					if (K_database_Pra == 1)
						Rec_[1].Pra_Add(Index, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
					if (K_database_Pra == 2)
						Rec_[1].Pra_Add(Index, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
				}
				if (this == &T)
				{
					if (K_database_Pra == 1)
						Rec_[1].Pra_Add(Index, ne[a][b] * n_T_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
					if (K_database_Pra == 2)
						Rec_[1].Pra_Add(Index, ne[a][b] * n_T_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
				}
			}
			else
			{
				if (K_database_Pra == 1)
					Rec_[1].Pra_Add(Index, ne[a][b] * n_D_1[a][b] * PRB12_H.cal(Te[a][b], ne[a][b]));
				if (K_database_Pra == 2)
					Rec_[1].Pra_Add(Index, ne[a][b] * n_D_1[a][b] * R2_1_8_H10.cal(ne[a][b], Te[a][b]) * qe);
			}
		}
	}
	else if (k == 5) // CD4 seeding
	{
		if (this == &CD4 || this == &CD3 || this == &CD2 || this == &CD1)
			source_stratum_ = SourceStratum::Methane;
		else if (this == &C)
			source_stratum_ = SourceStratum::Carbon;
		else if (this == &Ar)
			source_stratum_ = SourceStratum::Argon;
		else
			source_stratum_ = SourceStratum::Puff;
		primary_source_stratum_ = source_stratum_;
		record_source_launch = true;
		Charge_ = 0;
		ChargeTag_ = 0;
		fate_[0] = 3;
		sourcePar_[0] = 2;
		Tn_ = T_N;
		Weight_ = 1.;
		NumPar_now = Num_CD4_pump / (double)numPar_flight_CD4;
		if (this == &H2 || this == &D2 || this == &T2)
			NumPar_now *= 2;
		if (this == &H || this == &D || this == &T)
			NumPar_now *= 4;

		X_[0] = 1.75590002441406;
		X_[1] = (1.082 - 1.048) * Tools::Random() - 1.082;
		X_[2] = 0;

		XY_[0] = -1;
		XY_[1] = -1;
		Zone_ = 6;

		if (K_Maxwell == 1)
			vel = Tools::Maxwell(Tn_, mass_);
		else if (K_Maxwell == 2)
			vel = sqrt((3.0 * qe * Tn_) / mass_);
		Tools::calculateReflectionVelocity(V_, 0, 1, 0);
		// std::cout << "fashe: " << V_[0] << '\t' << V_[1] << '\t' << V_[2] << endl;
	}
	else if (k == 6) // Calculate the velocity after the Collision
	{
		/// Conservation of energy after collision and conservation of momentum
		/*if (fate_[0] != 9 && (fate_[0] >= 7 || fate_[0] <= 14))
			if (sourcePar_[0] == 4)
			{
				double V_temp1[3], V_temp2[3] = {Tools::Random(), Tools::Random(), Tools::Random()};
				for (int i = 0; i < 3; i++)
					V_temp1[i] = Tools::intersect(V_temp2, V_, i);
				V_temp2[0] = sqrt(Tools::sqr(V_temp1[0]) + Tools::sqr(V_temp1[1]) + Tools::sqr(V_temp1[2]));
				V_temp2[1] = sqrt(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
				for (int i = 0; i < 3; i++)
					V_[i] = V_[i] + V_temp1[i] / V_temp2[0] * V_temp2[1];
				return;
			}*/

		/// Energy is conserved after a collision but momentum is not
		vel = sqrt(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
		// std::cout << fate_[0] << '\t' << sourcePar_[0] << '\t';
		// std::cout << Tn_ << '\t' << vel << '\t';
		for (int i = 0; i < 3; i++)
			V_[i] = V_[i] / vel;
		if (K_Maxwell == 1)
			vel = Tools::Maxwell(Tn_, mass_);
		else if (K_Maxwell == 2)
			vel = sqrt((3.0 * qe * Tn_) / mass_);
		// std::cout << vel << endl;
		if (Charge_ != 0)
			VtoVcharge();
	}
	else if (k == 7) // Cross-CX between D and T
	{
		/*m_A for Ion, m_B for Neutral, R is the same
		unit vector with a random direction			*/
		double V_ion[3], V_temp[3], m_A, m_B, Modules;
		if (this == &T || this == &T2)
		{
			m_A = Dmass;
			for (int i = 0; i < 3; i++)
				V_ion[i] = V_D_1_now[i];
		}
		if (this == &D || this == &D2)
		{
			m_A = Tmass;
			for (int i = 0; i < 3; i++)
				V_ion[i] = V_T_1_now[i];
		}
		m_B = mass_;
		if (Charge_ == 0)
			for (int i = 0; i < 3; i++)
				V_temp[i] = V_[i];
		else
		{
			pause();
			const double Rand_temp1 = isotropicPolarAngle();
			const double Rand_temp2 = 2.0 * pi * Tools::Random();
			double V_temp1[3], V_temp2[3];
			V_temp1[0] = sin(Rand_temp1) * sin(Rand_temp2);
			V_temp1[1] = sin(Rand_temp1) * cos(Rand_temp2);
			V_temp1[2] = cos(Rand_temp1);
			V_temp2[0] = V_temp1[1] * B[XY_[0]][XY_[1]][2] - V_temp1[2] * B[XY_[0]][XY_[1]][1];
			V_temp2[1] = V_temp1[2] * B[XY_[0]][XY_[1]][0] - V_temp1[0] * B[XY_[0]][XY_[1]][2];
			V_temp2[2] = V_temp1[0] * B[XY_[0]][XY_[1]][1] - V_temp1[1] * B[XY_[0]][XY_[1]][0];
			double Module = sqrt(Tools::sqr(V_temp2[0]) + Tools::sqr(V_temp2[1]) + Tools::sqr(V_temp2[2]));
			V_temp[0] = V_Charge_[0] + V_Charge_[7] * V_temp2[0] / Module; // * erx[XY_[0]][XY_[1]];
			V_temp[1] = V_Charge_[1] + V_Charge_[7] * V_temp2[1] / Module; // * ery[XY_[0]][XY_[1]];
			V_temp[2] = V_Charge_[2] + V_Charge_[7] * V_temp2[2] / Module;
		}
		double Vtheta, Vphi;
		if (K_test3)
		{
			std::cout << "1V of ion: " << V_ion[0] << ", " << V_ion[1] << ", " << V_ion[2] << " T:"
					  << 1. / 2. * m_A * (Tools::sqr(V_ion[0]) + Tools::sqr(V_ion[1]) + Tools::sqr(V_ion[2])) / qe << endl;
			std::cout << "1V of neu: " << V_temp[0] << ", " << V_temp[1] << ", " << V_temp[2] << " T:"
					  << 1. / 2. * m_B * (Tools::sqr(V_temp[0]) + Tools::sqr(V_temp[1]) + Tools::sqr(V_temp[2])) / qe << endl;
		}
		Vtheta = 2 * pi * Tools::Random();
		Vphi = isotropicPolarAngle();
		Modules = sqrt(Tools::sqr(V_temp[0] - V_ion[0]) +
					   Tools::sqr(V_temp[1] - V_ion[1]) + Tools::sqr(V_temp[2] - V_ion[2]));
		// z = 1 for particle B, z = 2 for particle A
		V_1[0] = 1.0 / (m_A + m_B) * (m_A * V_ion[0] + m_B * V_temp[0] - m_A * Modules * sin(Vphi) * cos(Vtheta));
		V_1[1] = 1.0 / (m_A + m_B) * (m_A * V_ion[1] + m_B * V_temp[1] - m_A * Modules * sin(Vphi) * sin(Vtheta));
		V_1[2] = 1.0 / (m_A + m_B) * (m_A * V_ion[2] + m_B * V_temp[2] - m_A * Modules * cos(Vphi));
		V_2[0] = 1.0 / (m_A + m_B) * (m_A * V_ion[0] + m_B * V_temp[0] + m_B * Modules * sin(Vphi) * cos(Vtheta));
		V_2[1] = 1.0 / (m_A + m_B) * (m_A * V_ion[1] + m_B * V_temp[1] + m_B * Modules * sin(Vphi) * sin(Vtheta));
		V_2[2] = 1.0 / (m_A + m_B) * (m_A * V_ion[2] + m_B * V_temp[2] + m_B * Modules * cos(Vphi));
		if (K_test3)
		{
			std::cout << "2V of neu: " << V_1[0] << ", " << V_1[1] << ", " << V_1[2] << " T:"
					  << 1. / 2. * m_B * (Tools::sqr(V_1[0]) + Tools::sqr(V_1[1]) + Tools::sqr(V_1[2])) / qe << endl;
			std::cout << "2V of ion: " << V_2[0] << ", " << V_2[1] << ", " << V_2[2] << " T:"
					  << 1. / 2. * m_A * (Tools::sqr(V_2[0]) + Tools::sqr(V_2[1]) + Tools::sqr(V_2[2])) / qe << endl;
		}
		if (z == 1)
		{
			for (int i = 0; i < 3; i++)
				V_[i] = V_1[i];
		}
		if (z == 2)
		{
			for (int i = 0; i < 3; i++)
				V_[i] = V_2[i];
		}
		// setfate(0, "rec", "D");
		vel = 1.;
	}
	else if (k == 8)
	{
		source_stratum_ = SourceStratum::Puff;
		primary_source_stratum_ = source_stratum_;
		record_source_launch = true;
		// Classical EAST: the vertical segment 115 of wall_segment.txt; otherwise PuffWallSegment.
		const int puff_segment = PuffWallSegment;
		if (puff_segment < 0 || puff_segment >= Grid1.Wall_num())
			throw std::runtime_error("PuffWallSegment is outside shapedata/wall_segment.txt");
		double Cos_temp = 0, Sin_temp = 1;
		if (WideGridMode)
		{
			Cos_temp = Grid4.Wall_.Cos_Wall(puff_segment);
			Sin_temp = Grid4.Wall_.Sin_Wall(puff_segment);
		}
		Charge_ = 0;
		ChargeTag_ = 0;
		fate_[0] = 3;
		sourcePar_[0] = 2;
		Tn_ = T_N;
		Weight_ = 1.;
		if (this == &D2)
		{
			NumPar_now = Num_D2_pump / (double)numPar_flight_D2;
		}
		if (this == &T2)
		{
			NumPar_now = Num_T2_pump / (double)numPar_flight_T2;
		}

		// location of pumping
		double rand_temp = Tools::Random();
		X_[0] = (Grid1.Wall(puff_segment + 1, 0) - Grid1.Wall(puff_segment, 0)) * rand_temp + Grid1.Wall(puff_segment, 0);
		X_[1] = (Grid1.Wall(puff_segment + 1, 1) - Grid1.Wall(puff_segment, 1)) * rand_temp + Grid1.Wall(puff_segment, 1);
		X_[2] = 0;
		XY_[0] = -1;
		XY_[1] = -1;
		Zone_ = 6;

		if (K_Maxwell == 1)
			vel = Tools::Maxwell(Tn_, mass_);
		else if (K_Maxwell == 2)
			vel = sqrt((3.0 * qe * Tn_) / mass_);

		Tools::calculateReflectionVelocity(V_, Cos_temp, Sin_temp, 0);
		// std::cout << "fashe: " << V_[0] << '\t' << V_[1] << '\t' << V_[2] << endl;
		// std::cout << V_[0] << V_[1] << V_[2] << endl;
	}
	else if (k == 9 && NNCollisionModel == 1) // EIRENE BGK n-n collision
	{
		// Exchange of identity (veloel.f, IFLAG=-1 for bgk partners): the post-collision
		// velocity is sampled from the virtual background Maxwellian and does not depend on
		// the pre-collision velocity. Self collisions use the species' own moments; cross
		// collisions use the modbgk.f mixture u_12 = (m1 u1 + m2 u2)/(m1 + m2),
		// T_12 = T1 + RM (T2 - T1 + m2 |u1 - u2|^2 / 6), RM = 2 m1 m2 / (m1 + m2)^2.
		if (!(this == &D || this == &D2) || (z != 1 && z != 2))
			throw std::logic_error("NNCollisionModel 1 supports D/D2 test particles only");
		const bool test_is_molecule = (this == &D2);
		const double t1 = std::max(test_is_molecule ? T_D2_0_Tri[Tri_Index_] : T_D_0_Tri[Tri_Index_], 0.);
		const std::vector<double> &u1 = test_is_molecule ? ua_D2_0_Tri[Tri_Index_] : ua_D_0_Tri[Tri_Index_];
		const bool partner_is_molecule = (z == 2);
		double t_virtual = t1;
		std::vector<double> u_virtual(u1);
		if (partner_is_molecule != test_is_molecule)
		{
			const double m1 = mass_;
			const double m2 = partner_is_molecule ? D2mass : Dmass;
			const double t2 = std::max(partner_is_molecule ? T_D2_0_Tri[Tri_Index_] : T_D_0_Tri[Tri_Index_], 0.);
			const std::vector<double> &u2 = partner_is_molecule ? ua_D2_0_Tri[Tri_Index_] : ua_D_0_Tri[Tri_Index_];
			double du2 = 0.;
			for (int i = 0; i < 3; i++)
			{
				u_virtual[i] = (m1 * u1[i] + m2 * u2[i]) / (m1 + m2);
				du2 += Tools::sqr(u1[i] - u2[i]);
			}
			const double rm = 2. * m1 * m2 / Tools::sqr(m1 + m2);
			t_virtual = std::max(t1 + rm * (t2 - t1 + 0.5 * m2 * du2 / qe / 3.), 0.);
		}
		const std::array<double, 3> sampled = sampleThermalVelocity(t_virtual, mass_, u_virtual);
		for (int i = 0; i < 3; i++)
			V_[i] = sampled[i];
		vel = 1.;
	}
	else if (k == 9) // Calculation of elastic collision with neutral particle
	{
		/*m_A for Ion, m_B for Neutral, R is the same
		unit vector with a random direction			*/
		double V_ion[3], V_temp[3], m_A = 0.0, m_B, Modules;
		if (z == 1)
		{
			std::array<double, 3> sampled_velocity{};
			if (this == &H || this == &H2)
			{
				m_A = Hmass;
				sampled_velocity = sampleThermalVelocity(T_H_0_Tri[Tri_Index_], Hmass, ua_H_0_Tri[Tri_Index_]);
			}
			else if (this == &D || this == &D2)
			{
				m_A = Dmass;
				sampled_velocity = sampleThermalVelocity(T_D_0_Tri[Tri_Index_], Dmass, ua_D_0_Tri[Tri_Index_]);
			}
			else if (this == &T || this == &T2)
			{
				m_A = Tmass;
				sampled_velocity = sampleThermalVelocity(T_T_0_Tri[Tri_Index_], Tmass, ua_T_0_Tri[Tri_Index_]);
			}
			std::copy(sampled_velocity.begin(), sampled_velocity.end(), V_ion);
		}
		else if (z == 2)
		{
			std::array<double, 3> sampled_velocity{};
			if (this == &H || this == &H2)
			{
				m_A = H2mass;
				sampled_velocity = sampleThermalVelocity(T_H2_0_Tri[Tri_Index_], H2mass, ua_H2_0_Tri[Tri_Index_]);
			}
			else if (this == &D || this == &D2)
			{
				m_A = D2mass;
				sampled_velocity = sampleThermalVelocity(T_D2_0_Tri[Tri_Index_], D2mass, ua_D2_0_Tri[Tri_Index_]);
			}
			else if (this == &T || this == &T2)
			{
				m_A = T2mass;
				sampled_velocity = sampleThermalVelocity(T_T2_0_Tri[Tri_Index_], T2mass, ua_T2_0_Tri[Tri_Index_]);
			}
			std::copy(sampled_velocity.begin(), sampled_velocity.end(), V_ion);
		}
		if (m_A <= 0.0)
			throw std::logic_error("Unsupported isotope in neutral-neutral collision");
		m_B = mass_;
		if (Charge_ == 0)
			for (int i = 0; i < 3; i++)
				V_temp[i] = V_[i];
		else
		{
			std::cout << "The Cahrge_ is wrong!" << endl;
			pause();
			const double Rand_temp1 = isotropicPolarAngle();
			const double Rand_temp2 = 2.0 * pi * Tools::Random();
			double V_temp1[3], V_temp2[3];
			V_temp1[0] = sin(Rand_temp1) * sin(Rand_temp2);
			V_temp1[1] = sin(Rand_temp1) * cos(Rand_temp2);
			V_temp1[2] = cos(Rand_temp1);
			V_temp2[0] = V_temp1[1] * B[XY_[0]][XY_[1]][2] - V_temp1[2] * B[XY_[0]][XY_[1]][1];
			V_temp2[1] = V_temp1[2] * B[XY_[0]][XY_[1]][0] - V_temp1[0] * B[XY_[0]][XY_[1]][2];
			V_temp2[2] = V_temp1[0] * B[XY_[0]][XY_[1]][1] - V_temp1[1] * B[XY_[0]][XY_[1]][0];
			double Module = sqrt(Tools::sqr(V_temp2[0]) + Tools::sqr(V_temp2[1]) + Tools::sqr(V_temp2[2]));
			V_temp[0] = V_Charge_[0] + V_Charge_[7] * V_temp2[0] / Module; // * erx[XY_[0]][XY_[1]];
			V_temp[1] = V_Charge_[1] + V_Charge_[7] * V_temp2[1] / Module; // * ery[XY_[0]][XY_[1]];
			V_temp[2] = V_Charge_[2] + V_Charge_[7] * V_temp2[2] / Module;
		}
		double Vtheta, Vphi;
		if (K_test3)
		{
			std::cout << "1V of ion: " << V_ion[0] << ", " << V_ion[1] << ", " << V_ion[2] << " T:"
					  << 1. / 2. * m_A * (Tools::sqr(V_ion[0]) + Tools::sqr(V_ion[1]) + Tools::sqr(V_ion[2])) / qe << endl;
			std::cout << "1V of neu: " << V_temp[0] << ", " << V_temp[1] << ", " << V_temp[2] << " T:"
					  << 1. / 2. * m_B * (Tools::sqr(V_temp[0]) + Tools::sqr(V_temp[1]) + Tools::sqr(V_temp[2])) / qe << endl;
		}
		Vtheta = 2 * pi * Tools::Random();
		Vphi = isotropicPolarAngle();
		Modules = sqrt(Tools::sqr(V_temp[0] - V_ion[0]) + Tools::sqr(V_temp[1] - V_ion[1]) + Tools::sqr(V_temp[2] - V_ion[2]));
		// z = 1 for particle B, z = 2 for particle A
		V_1[0] = 1.0 / (m_A + m_B) * (m_A * V_ion[0] + m_B * V_temp[0] - m_A * Modules * sin(Vphi) * cos(Vtheta));
		V_1[1] = 1.0 / (m_A + m_B) * (m_A * V_ion[1] + m_B * V_temp[1] - m_A * Modules * sin(Vphi) * sin(Vtheta));
		V_1[2] = 1.0 / (m_A + m_B) * (m_A * V_ion[2] + m_B * V_temp[2] - m_A * Modules * cos(Vphi));
		V_2[0] = 1.0 / (m_A + m_B) * (m_A * V_ion[0] + m_B * V_temp[0] + m_B * Modules * sin(Vphi) * cos(Vtheta));
		V_2[1] = 1.0 / (m_A + m_B) * (m_A * V_ion[1] + m_B * V_temp[1] + m_B * Modules * sin(Vphi) * sin(Vtheta));
		V_2[2] = 1.0 / (m_A + m_B) * (m_A * V_ion[2] + m_B * V_temp[2] + m_B * Modules * cos(Vphi));
		if (K_test3)
		{
			std::cout << "2V of neu: " << V_1[0] << ", " << V_1[1] << ", " << V_1[2] << " T:"
					  << 1. / 2. * m_B * (Tools::sqr(V_1[0]) + Tools::sqr(V_1[1]) + Tools::sqr(V_1[2])) / qe << endl;
			std::cout << "2V of ion: " << V_2[0] << ", " << V_2[1] << ", " << V_2[2] << " T:"
					  << 1. / 2. * m_A * (Tools::sqr(V_2[0]) + Tools::sqr(V_2[1]) + Tools::sqr(V_2[2])) / qe << endl;
		}
		// z selects an atomic or molecular background. The tracked test
		// particle is B, so both cases must retain the V_1 branch.
		if (z == 1 || z == 2)
		{
			for (int i = 0; i < 3; i++)
				V_[i] = V_1[i];
		}
		// setfate(0, "rec", "D");
		vel = 1.;
	}
	for (int i = 0; i < 3; i++)
		V_[i] *= vel;
	// Keep per-particle energy consistent with the sampled velocity.  Tn_ is
	// later used by wall/target energy tallies and reflection models.
	CalTn();
	if (MeshMode == 3 && !in_additional_cell_ &&
		(surface_reemission_type == 11 || surface_reemission_type == 1))
	{
		int reemission_triangle = -1;
		double x_inside = X_[0];
		double y_inside = X_[1];
		if (surface_reemission_type == 1)
		{
			const int impact_triangle = Tri_Index_;
			reemission_triangle = Grid4.targetIndex(surface_reemission_index, 0);
			bool reemission_positioned = placePointInsideTriangleAlongVelocity(
					reemission_triangle, x_inside, y_inside, V_) ||
				nudgePointInsideTriangle(reemission_triangle, x_inside, y_inside);
			if (!reemission_positioned)
			{
				reemission_triangle = impact_triangle;
				x_inside = X_[0];
				y_inside = X_[1];
				reemission_positioned = placePointInsideTriangleAlongVelocity(
						reemission_triangle, x_inside, y_inside, V_) ||
					nudgePointInsideTriangle(reemission_triangle, x_inside, y_inside);
			}
			if (!reemission_positioned)
				throw std::runtime_error(
					"Cannot place target re-emission inside its plasma triangle");
		}
		else
		{
			if (placePointInsideTriangleAlongVelocity(
					Tri_Index_, x_inside, y_inside, V_))
				reemission_triangle = Tri_Index_;
			else
			{
				for (double offset : {1.e-9, 1.e-8, 1.e-7, 1.e-6, 1.e-5})
				{
					const double speed_rz = std::hypot(V_[0], V_[1]);
					if (speed_rz <= 1.e-20)
						break;
					x_inside = X_[0] + V_[0] / speed_rz * offset;
					y_inside = X_[1] + V_[1] / speed_rz * offset;
					reemission_triangle = findTriangleContainingPoint(x_inside, y_inside);
					if (reemission_triangle >= 0)
						break;
				}
			}
		}
		if (reemission_triangle >= 0)
		{
			Tri_Index_ = reemission_triangle;
			X_[0] = x_inside;
			X_[1] = y_inside;
			X_new_[0] = X_[0];
			X_new_[1] = X_[1];
			synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
			GridIndex_ = XY_[0] >= 0 && XY_[1] >= 0
				? gridIndex2D(XY_[0], XY_[1])
				: -1;
		}
	}
	if (importance_region_ < 0)
		importance_region_ = PhysicalImportanceRegion();
	if (target_launch_index >= 0)
		recordTargetLaunch(target_launch_index, target_launch_position_fraction);
	if (surface_reemission_type == 11 || surface_reemission_type == 1)
		recordSurfaceReemission(
			surface_reemission_type, surface_reemission_index,
			surface_reemission_tangent_cos, surface_reemission_tangent_sin);
	if (record_source_launch)
		recordSourceLaunch();
	// std::cout << V_[0] << V_[1] << V_[2] << endl;
}

double Particle::lambda(int i, int j, int charge)
{
	return lambda_[i][j][charge];
}

double Particle::lambda_min(int charge)
{
	return lambda_min_[charge];
}

double Particle::lambda_now()
{
	return lambda_now_;
}

void Particle::CalTn()
{
	/*if (Charge_ == 0)
			Tn_ = 1.0 / 2 * mass_ * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] *
	V_[2]); else Tn_ = 1.0 / 2 * mass_ * (V_Charge_[3] * V_Charge_[3] +
	V_Charge_[7] * V_Charge_[7]);*/
	// std::cout << name_ << Charge_ << '\t' << Tn_ << '\t';
	Tn_ = 1.0 / 3.0 * mass_ * (Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
	completeLastCx();
	// std::cout << Tn_ << '\t' << fate_[0] << '\t' << sourcePar_[0] << endl;
	/*if (Tn_ < 1e-3)
	{
		std::cerr << Tn_ << " velocity is too small"
				  << "\t";
		std::cerr << name_ << '\t' << Charge_ << "+" << '\t' << fate_[0] << endl;
		// exit(3);
	}
	if (Tn_ > 1e3)
	{
		std::cerr << Tn_ << " velocity is too huge"
				  << "\t";
		std::cerr << name_ << '\t' << Charge_ << "+" << '\t' << fate_[0] << endl;
		// exit(3);
	}*/
}

void Particle::VtoVcharge()
{
	V_Charge_[3] = B[XY_[0]][XY_[1]][0] * V_[0] + B[XY_[0]][XY_[1]][1] * V_[1] + B[XY_[0]][XY_[1]][2] * V_[2];
	V_Charge_[0] = V_Charge_[3] * B[XY_[0]][XY_[1]][0];
	V_Charge_[1] = V_Charge_[3] * B[XY_[0]][XY_[1]][1];
	V_Charge_[2] = V_Charge_[3] * B[XY_[0]][XY_[1]][2];
	V_Charge_[4] = V_[0] - V_Charge_[0];
	V_Charge_[5] = V_[1] - V_Charge_[1];
	V_Charge_[6] = V_[2] - V_Charge_[2];
	V_Charge_[7] = sqrt(Tools::sqr(V_Charge_[4]) + Tools::sqr(V_Charge_[5]) + Tools::sqr(V_Charge_[6]));
	ChargeTag_ = 1;
}

void Particle::VchargetoV()
{
	const double Rand_temp1 = isotropicPolarAngle();
	const double Rand_temp2 = 2.0 * pi * Tools::Random();
	double V_temp1[3], V_temp2[3];
	V_temp1[0] = sin(Rand_temp1) * sin(Rand_temp2);
	V_temp1[1] = sin(Rand_temp1) * cos(Rand_temp2);
	V_temp1[2] = cos(Rand_temp1);
	V_temp2[0] = V_temp1[1] * B[XY_[0]][XY_[1]][2] - V_temp1[2] * B[XY_[0]][XY_[1]][1];
	V_temp2[1] = V_temp1[2] * B[XY_[0]][XY_[1]][0] - V_temp1[0] * B[XY_[0]][XY_[1]][2];
	V_temp2[2] = V_temp1[0] * B[XY_[0]][XY_[1]][1] - V_temp1[1] * B[XY_[0]][XY_[1]][0];
	double Module = sqrt(Tools::sqr(V_temp2[0]) + Tools::sqr(V_temp2[1]) + Tools::sqr(V_temp2[2]));
	V_[0] = V_Charge_[0] + V_Charge_[7] * V_temp2[0] / Module; // * erx[XY_[0]][XY_[1]];
	V_[1] = V_Charge_[1] + V_Charge_[7] * V_temp2[1] / Module; // * ery[XY_[0]][XY_[1]];
	V_[2] = V_Charge_[2] + V_Charge_[7] * V_temp2[2] / Module;
	ChargeTag_ = 0;
}

void Particle::Vchargefix()
{
	V_Charge_[0] = V_Charge_[3] * B[XY_[0]][XY_[1]][0];
	V_Charge_[1] = V_Charge_[3] * B[XY_[0]][XY_[1]][1];
	V_Charge_[2] = V_Charge_[3] * B[XY_[0]][XY_[1]][2];
}

void Particle::advanceChargedMinimalTrace(double requested_dt)
{
	if (ChargeTag_ == 0)
		VtoVcharge();
	const double speed = std::sqrt(
		V_Charge_[0] * V_Charge_[0] +
		V_Charge_[1] * V_Charge_[1] +
		V_Charge_[2] * V_Charge_[2]);
	const double step_dt = MeshMode == 3 ? triangleStepLimit(Tri_Index_, speed, requested_dt) : requested_dt;
	dt_ = step_dt;
	divimp_F(step_dt);
	divimp_Ti(step_dt);
	Vchargefix();
	for (int i = 0; i < 3; ++i)
	{
		V_[i] = V_Charge_[i];
		X_new_[i] = X_[i] + step_dt * V_[i];
	}
	divimp_E(step_dt);
	if (K_EcrossBDrift)
		divimp_drift_E(step_dt);
	if (K_abnormal_transport)
		if (XY_[0] > 1 && XY_[0] < poloidalLastIndex())
			divimp_anomalous_diffusion();
}

bool Particle::isHydrogenMoleculeIon() const
{
	return Charge_ == 1 && (name_ == "H2" || name_ == "D2" || name_ == "T2");
}

void Particle::markD2pJustCreated(bool created_by_cx)
{
	D2p_current_flight_steps_ = 0;
	if (this != &D2)
		return;
	markChargedIntermediateSinceLastCx();
	D2p_current_created_by_cx_ = created_by_cx;
	const int source = created_by_cx ? 1 : 0;
	const double represented_weight = diagnosticEventWeight();
	const double neutral_speed = std::sqrt(
		V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]);
	const double v_parallel =
		B[XY_[0]][XY_[1]][0] * V_[0] +
		B[XY_[0]][XY_[1]][1] * V_[1] +
		B[XY_[0]][XY_[1]][2] * V_[2];
	const double v_perp = std::sqrt(std::max(
		0., neutral_speed * neutral_speed - v_parallel * v_parallel));
	const double charge_speed = std::sqrt(
		V_Charge_[0] * V_Charge_[0] +
		V_Charge_[1] * V_Charge_[1] +
		V_Charge_[2] * V_Charge_[2]);
	const double neutral_energy =
		0.5 * mass_ * neutral_speed * neutral_speed / qe;
	const double charge_energy =
		0.5 * mass_ * charge_speed * charge_speed / qe;
	++D2p_initial_velocity_events_[source];
	D2p_initial_velocity_weight_[source] += represented_weight;
	D2p_initial_sum_weight_neutral_speed_[source] += represented_weight * neutral_speed;
	D2p_initial_sum_weight_charge_speed_[source] += represented_weight * charge_speed;
	D2p_initial_sum_weight_abs_v_parallel_[source] +=
		represented_weight * std::abs(v_parallel);
	D2p_initial_sum_weight_v_perp_[source] += represented_weight * v_perp;
	D2p_initial_sum_weight_neutral_energy_[source] += represented_weight * neutral_energy;
	D2p_initial_sum_weight_charge_energy_[source] += represented_weight * charge_energy;
	if (D2p_initial_velocity_events_[source] == 1)
		D2p_initial_min_charge_speed_[source] = charge_speed;
	else
		D2p_initial_min_charge_speed_[source] =
			std::min(D2p_initial_min_charge_speed_[source], charge_speed);
	D2p_initial_max_charge_speed_[source] =
		std::max(D2p_initial_max_charge_speed_[source], charge_speed);
	if (created_by_cx)
	{
		++D2p_created_by_cx_;
		D2p_created_by_cx_weight_ += represented_weight;
	}
	else
	{
		++D2p_created_by_ion_;
		D2p_created_by_ion_weight_ += represented_weight;
	}
}

void Particle::track()
{
	if (this == &D)
	{
		if (Charge_ > 0)
		{
			std::cout << fatename(fate_[0]) << ',' << sourcename(sourcePar_[0]) << endl;
			exit(5);
		}
	}
	/*if (Zone_ == 7)
	{
		std::cout << name() << ',' << Charge() << ',' << fatename(fate_[0]) << ',' << sourcename(sourcePar_[0]) << endl;
		std::cout << "X," << X(0) << ',' << X(1) << ';' << X_new(0) << ',' << X_new(1) << endl;
		std::cout << "I don't know where the Particle is." << endl;
		std::cout << "Zone has been 7." << endl;
		exit(0);
	}*/
	if (MeshMode == 1)
	{
		if (Zone_ != 1)
		{
			for (int i = 0; i < 3; i++)
				Xold_[i] = X_new_[i];
		}
		// std::cout << Zone_ << '\t' << Charge_ << "+\t" << endl;
		if (Charge_ == 0)
		{
			if (ChargeTag_ == 1)
			{
				VchargetoV();
				CalTn();
				// std::cout << name_ << '\t' << Charge_ << "+\t" << ChargeTag_ << endl;
			}
			if (K_flight == 1 || K_flight == 3)
			{
				IfColl_ = 0;
				/*if (Zone_ <= 5 && boundary_start_ && IfParticleOut(boundary_start_))
				{
					XY_[0] = XY_new_[0];
					XY_[1] = XY_new_[1];
					Zone_ = Zone_new_;
				}
				boundary_start_ = 0;
				XY_new_[0] = -2;
				XY_new_[1] = -2;*/
				d_flight_ = 1.;
				Rand_flight_ = Tools::Random();
				while (!IfColl_ && Zone_ < 6 && Zone_ > 1)
				{
					/*if (boundary_start_ && IfParticleOut(boundary_start_))
					{
						XY_[0] = XY_new_[0];
						XY_[1] = XY_new_[1];
						Zone_ = Zone_new_;
						if (Zone_ > 5)
							break;
					}
					boundary_start_ = 0;
					XY_new_[0] = -2;
					XY_new_[1] = -2;*/
					// dt_ = -log(Tools::Random()) * lambda_min_[XY_[0]][XY_[1]][Charge_];
					/*if (boundary_start_)
					{
						if (XY_new_[0] == 0)
						{
							std::cout << "why?" << endl;
						}
						XY_[0] = XY_new_[0];
						XY_[1] = XY_new_[1];
						Zone_ = Zone_new_;
						boundary_start_ = 0;
						XY_new_[0] = -2;
						XY_new_[1] = -2;
					}*/
					if (K_Tn == 1)
					{
						CalLambda();
						if (K_flight == 1)
						{
							dt_ = lambda_now_;
						}
						else if (K_flight == 3)
						{
							dt_ = -log(Tools::Random()) * lambda_min_[Charge_];
						}
						/*if (dt_ <= 0)
						{
							std::cout << name_ + " dt = 0" << endl;
							// pause();
							exit(0);
						}*/
					}
					else if (K_Tn == 2)
					{
						if (K_flight == 1)
						{
							dt_ = lambda_[XY_[0]][XY_[1]][Charge_];
						}
						else if (K_flight == 3)
						{
							dt_ = -log(Tools::Random()) * lambda_min_[Charge_];
						}
					}
					if (XY_[0] == -1 || XY_[1] == -1)
					{
						std::cout << "dt_ was calculated error!" << endl;
						std::cout << name() << ',' << Charge() << ',' << fatename(fate_[0]) << ',' << sourcename(sourcePar_[0]) << endl;
						std::cout << "X," << X(0) << ',' << X(1) << ';' << X_new(0) << ',' << X_new(1) << endl;
						// pause();
						exit(0);
					}
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] + V_[i] * dt_;
					// std::cout << "dt=" << dt_ << endl;
					Caltrace();
					/*if (!Grid1.IfinIndex(XY_[0], XY_[1], X_new_[0], X_new_[1]))
					{
						std::cout << name_ + ": " << X_[0] << "," << X_[1] << " " << X_new_[0] << "," << X_new_[1] << " " << XY_[0] << "," << XY_[1] << endl;
						std::cout << "the Caltrace() in Particle.cpp have some problem.\n";
					}*/
				}
				d_flight_ = 1.;
				if (K_test1)
				{
					std::cout << "see see what happened: " << endl;
					std::cout << "X," << X(0) << ',' << X(1) << ';' << X_new(0) << ',' << X_new(1) << endl;
				}
				if (Zone() > 5)
				{
					dt_ = 1000;
					double V_temp[3];
					V_temp[0] = V_[0] / sqrt(V_[0] * V_[0] + V_[1] * V_[1]);
					V_temp[1] = V_[1] / sqrt(V_[0] * V_[0] + V_[1] * V_[1]);
					for (int i = 0; i < 2; i++)
						X_new_[i] = X_[i] + dt_ * V_temp[i];

					if (K_test1)
					{
						std::cout << name_ << " X: " << X_[0] << ',' << X_[1] << '\t' << X_new_[0] << ',' << X_new_[1] << endl;
						std::cout << "V_temp: " << V_temp[0] << ',' << V_temp[1] << endl;
						std::cout << endl;
					}
				}
				/*else if (Zone() == 7)
				{
					dt_ = 1e-8;
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] + dt_ * V_[i];
				}*/
			}
			else if (K_flight == 2)
			{
				for (int i = 0; i < 3; i++)
					X_new_[i] = X_[i] + dt * V_[i];
				if (K_GRID)
					Grid1.Find(X_new_, &Zone_, XY_);
				else
					Find();
			}
			/*else if (K_flight == 3)
			{
				dt_ = -log(Tools::Random()) * lambda_min_[Charge_];
				for (int i = 0; i < 3; i++)
					X_new_[i] = X_[i] + dt_ * V_[i];
				if (K_GRID)
					Grid1.Find(X_new_, &Zone_, XY_);
				else
					Find();
			}*/
			if (Zone_ == 1)
			{
				int num_intersect = 0;
				if (IfFlightOut_ == 1)
				{
					num_intersect = 1;
					IfFlightOut_ = 0;
				}
				// std::cout << PP->X(0) << '\t' << PP->X(1) << '\t' << PP->X_new(0) << '\t' << PP->X_new(1) << endl;
				/*for (int i = 0; i < Grid1.Core_Boundry_num(); i++)
				{
					if (Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid1.Core_Boundry(i, 0), Grid1.Core_Boundry(i, 1), Grid1.Core_Boundry(i + 1, 0), Grid1.Core_Boundry(i + 1, 1), &InterscePoint[num_intersect][1], &InterscePoint[num_intersect][2]))
					{
						InterscePoint[num_intersect][0] = Tools::sqr(InterscePoint[num_intersect][1] - X_[0]) + Tools::sqr(InterscePoint[num_intersect][2] - X_[1]);
						InterscePoint[num_intersect][3] = i;
						InterscePoint[num_intersect++][4] = 18;
					}
				}
				if (num_intersect > 1)
				{
					for (int i = 1; i < num_intersect - 1; i++)
					{
						if (InterscePoint[i][0] < InterscePoint[0][0])
							for (int j = 0; j < 5; j++)
								InterscePoint[0][j] = InterscePoint[i][j];
					}
				}*/
				if (num_intersect < 1)
				{
					std::cout << name() << ',' << Charge() << ',' << fatename(fate_[0]) << ',' << sourcename(sourcePar_[0]) << endl;
					std::cout << "X," << X(0) << ',' << X(1) << ';' << X_new(0) << ',' << X_new(1) << endl;
					std::cout << "XY: " << XY(0) << ',' << XY(1) << '\t' << Zone_ << endl;
					std::cout << "I don't know where the Particle after fly in the Core." << endl;
					exit(0);
				}
				// Flux_CoreBoundry[(int)InterscePoint[0][3]][0] += Weight_ * NumPar_now;
				RecordCxFate(HighEnergyCxFate::CoreEscape);
				Weight_ = 0.;
				/*for (int i = 0; i < 3; i++)
				{
					X_new_[i] = Xold_[i];
				}
				Zone_ = Zone_old_;

				if (this == &H || this == &D || this == &T)
				{
					Ion_[Charge_].n_Add(XY_, collisionStatWeight());
					Ion_[Charge_].Mu_Add(XY_, 0.);
					Ion_[Charge_].E_Add(XY_, Tn_ * qe * collisionStatWeight());
					Weight_ = 0;
					setfate(1, 5, 18);
					// std::cerr << "Particle " << name_ << " has gone in core!" << endl;
					return;
				}
				else if (this == &H2 || this == &D2 || this == &T2)
				{
					Ion_.begin()->n_Add(XY_, collisionStatWeight());
					// Init(); // electron collision
					Charge_ = 1;
					if (!K_D2Flight)
					{
						addDensityStatGrid(XY_[0], XY_[1], Charge_, collisionStatWeight());
						Weight_ = 0;
						return;
					}
				}
				else
				{
					Charge_ += 1;
					track();
				}*/
			}

			/// if triangle is off
			/*while (Zone_ == 6)
			{
				if (K_flight == 1)
				{
					dt_ = log(Tools::Random()) * lambda_[XY_[0]][XY_[1]][Charge_];
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] - V_[i] * dt_ * 100.;
				}
				else if (K_flight == 2)
				{
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] + dt * V_[i] * 100.;
				}
			}*/
		}
		else if (Charge_ > 0)
		{
			advanceChargedMinimalTrace(dt);
			if (K_GRID)
				Grid1.Find(X_new_, &Zone_, XY_);
			else
				Find();
			/*if (Zone_ == 1)
			{
				for (int i = 0; i < 3; i++)
				{
					X_[i] = Xold_[i];
				}
				track();
			}
			if (Zone_ == 6)
				if (Tools::Random() < 0.95 && backGridBoundry)
				{
					for (int i = 0; i < 3; i++)
					{
						X_[i] = Xold_[i];
					}
					// Charge_ -= 1;
					setfate(0, 2, 19);
					track();
				}
				else
				{
					Charge_ -= 1;
					track();
				}*/
			// std::cout << V_Charge_[0] << '\t' << V_Charge_[1] << '\t' << V_Charge_[2]
			// << '\t' << V_Charge_[3] << '\t' << V_Charge_[4] << endl;
			// std::cout << V_[0] << '\t' << V_[1] << '\t' << V_[2] << endl;
		}
		// FluxCal_Grid();
	}
	else if (MeshMode == 3)
	{
		if (Zone_ != 1)
		{
			for (int i = 0; i < 3; i++)
				Xold_[i] = X_new_[i];
		}
		if (Charge_ == 0)
		{
			if (ChargeTag_ == 1)
			{
				VchargetoV();
				CalTn();
				// std::cout << name_ << '\t' << Charge_ << "+\t" << ChargeTag_ << endl;
			}
			if (!in_additional_cell_ &&
				(Tri_Index_ < 0 || static_cast<std::size_t>(Tri_Index_) >= Grid4.tris_.size() ||
				 !Grid4.Ifingrid(Tri_Index_, X_[0], X_[1])))
			{
				int tri = findTriangleContainingPoint(X_[0], X_[1]);
				if (tri < 0)
					tri = findTriangleTowardCentroid(Tri_Index_, X_[0], X_[1]);
				if (tri < 0)
					tri = findTriangleAlongRay(X_[0], X_[1], V_);
				if (tri < 0)
				{
					++neutral_launch_outside_loss_events_;
					neutral_launch_outside_loss_weight_ += diagnosticEventWeight();
					std::cerr << "MeshMode3 neutral launch outside tri mesh: name=" << name_
							  << " charge=" << Charge_
							  << " zone=" << Zone_
							  << " source_stratum=" << static_cast<int>(source_stratum_)
							  << " grid_index=" << GridIndex_
							  << " tri=" << Tri_Index_
							  << " x=" << X_[0] << "," << X_[1]
							  << " v=" << V_[0] << "," << V_[1] << "," << V_[2]
							  << std::endl;
					Weight_ = 0.;
					Zone_ = 7;
					return;
				}
				Tri_Index_ = tri;
				if (Grid4.if_in_plasmagrid(Tri_Index_) == 1)
				{
					XY_[0] = Tri_B2_[Tri_Index_][0];
					XY_[1] = Tri_B2_[Tri_Index_][1];
					Zone_ = zoneFromB2Index(XY_[0], XY_[1]);
				}
				else
				{
					XY_[0] = -1;
					XY_[1] = -1;
					Zone_ = 6;
				}
			}
			if (!in_additional_cell_)
				synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
			if (K_flight == 1 || K_flight == 3)
			{
				IfColl_ = 0;
				d_flight_ = 1.;
				Rand_flight_ = cx_flight_probe_ ? 0. : Tools::Random();
				unsigned long long neutral_tri_steps = 0;
				unsigned int neutral_tri_stall_steps = 0;
				while (!IfColl_ && Zone_ < 7)
				{
					if (++neutral_tri_steps > MaxNeutralTriSteps)
					{
						std::cerr << "MeshMode3 neutral exceeded max triangle steps: name=" << name_
								  << " charge=" << Charge_
								  << " zone=" << Zone_
								  << " tri=" << Tri_Index_
								  << " x=" << X_[0] << "," << X_[1]
								  << " x_new=" << X_new_[0] << "," << X_new_[1]
								  << std::endl;
						Weight_ = 0.;
						Zone_ = 7;
						return;
					}
					if (in_additional_cell_)
					{
						AdvanceAdditionalCell();
						if (Zone_ >= 7 || Weight_ <= 0.)
							return;
						neutral_tri_stall_steps = 0;
						continue;
					}
					synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
					const double x_before_trace = X_[0];
					const double y_before_trace = X_[1];
					if (K_Tn == 1)
					{
						CalLambda();
						if (K_flight == 1)
						{
							dt_ = lambda_now_;
						}
						else if (K_flight == 3)
						{
							dt_ = -log(Tools::Random()) * lambda_min_[Charge_];
						}
					}
					else if (K_Tn == 2)
					{
						if (K_flight == 1)
						{
							dt_ = lambda_[XY_[0]][XY_[1]][Charge_];
						}
						else if (K_flight == 3)
						{
							dt_ = -log(Tools::Random()) * lambda_min_[Charge_];
						}
					}
					if (!std::isfinite(dt_) || dt_ <= 0.)
					{
						dt_ = 1.e6 / std::max(
										 std::sqrt(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])),
										 1.);
					}
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] + V_[i] * dt_;
					Caltrace_Tri();
					if (!IfColl_ && Zone_ < 7 && !in_additional_cell_)
					{
						double step_rz = std::hypot(X_[0] - x_before_trace, X_[1] - y_before_trace);
						if ((!std::isfinite(step_rz) || step_rz < 1.e-9) &&
							(nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]) ||
							 [&]() {
								 int tri = findTriangleContainingPoint(X_[0], X_[1]);
								 if (tri < 0)
									 tri = findTriangleAlongRay(X_[0], X_[1], V_);
								 if (tri < 0)
									 return false;
								 Tri_Index_ = tri;
								 if (Zone_ < 6)
								 {
									 XY_[0] = Tri_B2_[Tri_Index_][0];
									 XY_[1] = Tri_B2_[Tri_Index_][1];
								 }
								 else
								 {
									 XY_[0] = -1;
									 XY_[1] = -1;
								 }
								 return nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
							 }()))
						{
							step_rz = std::hypot(X_[0] - x_before_trace, X_[1] - y_before_trace);
						}
						if (!std::isfinite(step_rz) || step_rz < 1.e-9)
							++neutral_tri_stall_steps;
						else
							neutral_tri_stall_steps = 0;
						if (neutral_tri_stall_steps > 8)
						{
							RecordCxFate(
								HighEnergyCxFate::NumericalLoss);
							++neutral_stall_loss_events_;
							neutral_stall_loss_weight_ += diagnosticEventWeight();
							std::cerr << "MeshMode3 neutral stalled at triangle boundary: name=" << name_
									  << " charge=" << Charge_
									  << " zone=" << Zone_
									  << " tri=" << Tri_Index_
									  << " x=" << X_[0] << "," << X_[1]
									  << " step_rz=" << step_rz
									  << std::endl;
							Weight_ = 0.;
							Zone_ = 7;
							return;
						}
					}
					if (Zone_ == 1)
					{
						RecordCxFate(
							HighEnergyCxFate::CoreEscape);
						++core_loss_events_;
						core_loss_weight_ += diagnosticEventWeight();
						Weight_ = 0.;
						return;
					}
					if (IfColl_ == 1)
					{
						return;
					}
					if (Weight_ <= 0.)
					{
						return;
					}
					if (Zone_ == 7)
					{
						if (InterscePoint[0][4] == 11) // wall
						{
							return;
						}
						else if (InterscePoint[0][4] == 1) // target
						{
							return;
						}
						else
						{
							std::cout << "InterscePoint: " << InterscePoint[0][4] << endl;
							pause();
						}
					}
				}
			}
		}
		else if (K_D2Flight && isHydrogenMoleculeIon())
		{
			if (Tri_Index_ < 0 || Tri_Index_ >= num_trimesh_ || Zone_ >= 6 ||
				XY_[0] < 0 || XY_[1] < 0 || Grid4.if_in_plasmagrid(Tri_Index_) != 1)
			{
				if (this == &D2)
				{
					++D2p_boundary_loss_;
					D2p_boundary_loss_weight_ += diagnosticEventWeight();
				}
				Weight_ = 0.;
				IfColl_ = 0;
				return;
			}
			if (++D2p_current_flight_steps_ > MaxD2pFlightSteps)
			{
				if (this == &D2)
				{
					++D2p_max_steps_loss_;
					D2p_max_steps_loss_weight_ += diagnosticEventWeight();
				}
				Weight_ = 0.;
				IfColl_ = 0;
				return;
			}

			const int start_tri = Tri_Index_;
			const int start_i = XY_[0];
			const int start_j = XY_[1];
			const double x_before[3] = {X_[0], X_[1], X_[2]};
			const std::vector<double> neutral_velocity = V_;
			advanceChargedMinimalTrace(dt);
			const double charge_speed = std::sqrt(
				V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]);
			const double neutral_speed = std::sqrt(
				neutral_velocity[0] * neutral_velocity[0] +
				neutral_velocity[1] * neutral_velocity[1] +
				neutral_velocity[2] * neutral_velocity[2]);
			if (!std::isfinite(charge_speed) || !std::isfinite(neutral_speed) ||
				charge_speed > D2pMaxAllowedSpeed || neutral_speed > D2pMaxAllowedSpeed ||
				!std::isfinite(X_new_[0]) || !std::isfinite(X_new_[1]) || !std::isfinite(X_new_[2]))
			{
				if (this == &D2)
				{
					++D2p_boundary_loss_;
					D2p_boundary_loss_weight_ += diagnosticEventWeight();
				}
				Weight_ = 0.;
				IfColl_ = 0;
				return;
			}
			const bool fallback_to_neutral_velocity = charge_speed < 1e-20;
			if (fallback_to_neutral_velocity)
			{
				V_ = neutral_velocity;
				for (int i = 0; i < 3; ++i)
					X_new_[i] = X_[i] + V_[i] * dt;
			}

			if (!std::isfinite(dt_) || dt_ <= 0.)
				dt_ = dt;
			d_flight_ = 1.;
			Rand_flight_ = 0.;
			IfColl_ = 0;
			Caltrace_Tri();

			const bool position_was_advanced =
				X_[0] != x_before[0] || X_[1] != x_before[1] || X_[2] != x_before[2];
			if (!position_was_advanced && Zone_ < 7)
				NumParStat();

			const double segment_dt =
				(std::isfinite(dt_trace_) && dt_trace_ > 0.) ? std::min(dt_trace_, dt_) : dt_;
			if (this == &D2 && start_tri >= 0 && start_tri < num_trimesh_)
			{
				const double represented_weight = diagnosticEventWeight();
				const double dx = X_[0] - x_before[0];
				const double dy = X_[1] - x_before[1];
				const double dz = X_[2] - x_before[2];
				const double segment_length = std::sqrt(dx * dx + dy * dy + dz * dz);
				const double ion_thermal_speed =
					Ti[start_i][start_j] > 0.
						? std::sqrt(3. * qe * Ti[start_i][start_j] / mass_)
						: 0.;
				Tri_D2p_track_time_[start_tri] += represented_weight * segment_dt;
				D2p_sum_weight_segment_dt_ += represented_weight * segment_dt;
				D2p_sum_weight_segment_length_ += represented_weight * segment_length;
				D2p_sum_weight_charge_speed_ += represented_weight * charge_speed;
				D2p_sum_weight_neutral_speed_ += represented_weight * neutral_speed;
				const double low_speed_thresholds[4] = {1., 10., 100., 1000.};
				for (int threshold = 0; threshold < 4; ++threshold)
				{
					if (charge_speed < low_speed_thresholds[threshold])
					{
						++D2p_low_charge_speed_count_[threshold];
						D2p_low_charge_speed_weight_dt_[threshold] +=
							represented_weight * segment_dt;
					}
				}
				if (segment_dt > 0.)
					D2p_sum_weight_segment_speed_ +=
						represented_weight * segment_length / segment_dt;
				if (neutral_speed > 0.)
					D2p_sum_weight_length_over_neutral_speed_ +=
						represented_weight * segment_length / neutral_speed;
				if (charge_speed > 0.)
					D2p_sum_weight_length_over_charge_speed_ +=
						represented_weight * segment_length / charge_speed;
				if (ion_thermal_speed > 0.)
					D2p_sum_weight_length_over_ion_thermal_speed_ +=
						represented_weight * segment_length / ion_thermal_speed;
				if (D2p_current_created_by_cx_)
				{
					if (neutral_speed > 0.)
						D2p_CX_sum_weight_length_over_neutral_speed_ +=
							represented_weight * segment_length / neutral_speed;
					if (ion_thermal_speed > 0.)
						D2p_CX_sum_weight_length_over_ion_thermal_speed_ +=
							represented_weight * segment_length / ion_thermal_speed;
				}
				D2p_sum_segment_dt_ += segment_dt;
				D2p_sum_segment_length_ += segment_length;
				if (D2p_track_steps_ == 0)
					D2p_min_charge_speed_ = charge_speed;
				else
					D2p_min_charge_speed_ = std::min(D2p_min_charge_speed_, charge_speed);
				D2p_max_charge_speed_ = std::max(D2p_max_charge_speed_, charge_speed);
				if (fallback_to_neutral_velocity)
				{
					++D2p_fallback_to_neutral_velocity_count_;
					D2p_fallback_to_neutral_velocity_weight_ += represented_weight;
				}
				++D2p_track_steps_;
			}

			if (Zone_ >= 6 || Tri_Index_ < 0 || Tri_Index_ >= num_trimesh_ ||
				XY_[0] < 0 || XY_[1] < 0 || Grid4.if_in_plasmagrid(Tri_Index_) != 1)
			{
				if (this == &D2)
				{
					const double event_weight = diagnosticEventWeight();
					++D2p_boundary_loss_;
					D2p_boundary_loss_weight_ += event_weight;
					Tri_D2p_boundary_loss_weight_[start_tri] += event_weight;
				}
				Weight_ = 0.;
				IfColl_ = 0;
				return;
			}

			const int reaction_tri = Tri_Index_;
			const int reaction_i = XY_[0];
			const int reaction_j = XY_[1];
			const double nu1 = DS_[1][0].cs(reaction_tri);
			const double nu2 = DS_[1][1].cs(reaction_tri);
			const double nu3 = DS_[1][2].cs(reaction_tri);
			const double nu_total = nu1 + nu2 + nu3;
			const double collision_probability =
				nu_total > 0. ? 1. - std::exp(-nu_total * segment_dt) : 0.;
			if (Tools::Random() < collision_probability)
			{
				DS_factor[0] = nu1;
				DS_factor[1] = nu2;
				DS_factor[2] = nu3;
				Tri_Index_ = reaction_tri;
				XY_[0] = reaction_i;
				XY_[1] = reaction_j;
				CalTn();
				const int channel = H2PCollCal();
				if (this == &D2 && channel >= 0 && channel < 3)
				{
					const double event_weight = diagnosticEventWeight();
					++D2p_DS_events_[channel];
					D2p_DS_weight_[channel] += event_weight;
					Tri_D2p_DS_weight_[reaction_tri][channel] += event_weight;
					if (channel == 1 || channel == 2)
					{
						const int product_index = channel - 1;
						const double product_multiplier = channel == 1 ? 1. : 2.;
						++D2p_secondary_D_events_[product_index];
						D2p_secondary_D_weight_[product_index] += product_multiplier * event_weight;

						Vector3 v_D2p(V_[0], V_[1], V_[2]);
						const double neutral_d_energy_eV = channel == 1 ? 4.3 : 16.0;
						const Vector3 v_D =
							calculate_dissociation_velocity(v_D2p, 2.0 * neutral_d_energy_eV, Dmass);
						P = &D;
						P->Particlefrom(this, product_multiplier, 0);
						P->setD2pOriginChannel(channel);
						P->V_[0] = v_D.x;
						P->V_[1] = v_D.y;
						P->V_[2] = v_D.z;
						P->setfate(0, channel == 1 ? 11 : 12, Index_);
						P->CalTn();
					}
				}
				Weight_ = 0.;
			}
			IfColl_ = 0;
			return;
		}
	}
}

void Particle::SampleIonVelocity(int isotope)
{
	double ion_mass;
	double parallel_flow;
	double *ion_velocity;

	if (isotope == 1)
	{
		ion_mass = Hmass;
		parallel_flow = ua_H_1[XY_[0]][XY_[1]];
		ion_velocity = V_H_1_now.data();
	}
	else if (isotope == 2)
	{
		ion_mass = Dmass;
		parallel_flow = ua_D_1[XY_[0]][XY_[1]];
		ion_velocity = V_D_1_now.data();
	}
	else
	{
		ion_mass = Tmass;
		parallel_flow = ua_T_1[XY_[0]][XY_[1]];
		ion_velocity = V_T_1_now.data();
	}

	const double Vtheta = 2 * pi * Tools::Random();
	const double Vphi = isotropicPolarAngle();
	double speed = 0.;
	if (K_Maxwell == 1)
		speed = Tools::Maxwell(Ti[XY_[0]][XY_[1]], ion_mass);
	else if (K_Maxwell == 2)
		speed = sqrt((3.0 * qe * Ti[XY_[0]][XY_[1]]) / ion_mass);

	ion_velocity[0] = speed * sin(Vphi) * cos(Vtheta) + parallel_flow * B[XY_[0]][XY_[1]][0];
	ion_velocity[1] = speed * sin(Vphi) * sin(Vtheta) + parallel_flow * B[XY_[0]][XY_[1]][1];
	ion_velocity[2] = speed * cos(Vphi) + parallel_flow * B[XY_[0]][XY_[1]][2];
}

std::uint64_t Particle::SampleDCxIonVelocity(bool conditional)
{
	if (!conditional)
	{
		SampleIonVelocity(2);
		return 1;
	}
	if (this != &D || Charge_ != 0 || K_Maxwell != 1 || K_database != 2 ||
		K_Vi != 1 || EireneHeavyEnergyScale != 1. || K_CX_DT)
		throw std::logic_error("Unsupported conditional D CX sampler configuration");
	static DCxReactionKernel kernel;
	const std::array<double,3> incoming{{V_[0],V_[1],V_[2]}};
	const auto sample = sampleDCxPartner(kernel,incoming,[this]() {
		SampleIonVelocity(2);
		return std::array<double,3>{{V_D_1_now[0],V_D_1_now[1],V_D_1_now[2]}};
	},[]() { return std::generate_canonical<double,53>(Tools::GetEngine()); });
	for (int c = 0; c < 3; ++c) V_D_1_now[c] = sample.velocity[c];
	return sample.proposals;
}

double Particle::D2ElasticScatteringCosine(int isotope) const
{
	if (XY_[0] < 0 || XY_[0] >= N_poloidal || XY_[1] < 0 || XY_[1] >= N_radial)
		return 0.0;

	double parallel_flow = 0.0;
	if (isotope == 1)
		parallel_flow = ua_H_1[XY_[0]][XY_[1]];
	else if (isotope == 2)
		parallel_flow = ua_D_1[XY_[0]][XY_[1]];
	else if (isotope == 3)
		parallel_flow = ua_T_1[XY_[0]][XY_[1]];
	else
		return 0.0;

	const int projectile_isotope = this == &D2 ? 2 : (this == &T2 ? 3 : 1);
	const double projectile_scale = isotopeMassScale(projectile_isotope);
	const double background_scale = isotopeMassScale(isotope);
	const double energy_eV =
		0.5 * mass_ *
		(Tools::sqr(V_[0] - parallel_flow * B[XY_[0]][XY_[1]][0]) +
		 Tools::sqr(V_[1] - parallel_flow * B[XY_[0]][XY_[1]][1]) +
		 Tools::sqr(V_[2] - parallel_flow * B[XY_[0]][XY_[1]][2])) /
		qe * projectile_scale;
	const double temperature_eV = Ti[XY_[0]][XY_[1]] * background_scale;
	const double total_rate = R0_3T_H3.cal(energy_eV, temperature_eV);
	const double diffusion_rate = R0_3D_H3.cal(energy_eV, temperature_eV);
	if (!(total_rate > 0.0) || !std::isfinite(total_rate) || !std::isfinite(diffusion_rate))
		return 0.0;

	// Match the first angular moment of EIRENE's 0.3T/0.3D data while
	// retaining the total 0.3T event frequency.
	const double mean_one_minus_cosine = std::clamp(diffusion_rate / total_rate, 0.0, 2.0);
	return 1.0 - mean_one_minus_cosine;
}

double Particle::SampleD2ElasticScatteringCosine(int isotope)
{
	double *ion_velocity = nullptr;
	double ion_mass = 0.;
	if (isotope == 1)
	{
		ion_velocity = V_H_1_now.data();
		ion_mass = Hmass;
	}
	else if (isotope == 2)
	{
		ion_velocity = V_D_1_now.data();
		ion_mass = Dmass;
	}
	else if (isotope == 3)
	{
		ion_velocity = V_T_1_now.data();
		ion_mass = Tmass;
	}
	else
		return 0.;

	if (D2ElasticModel == 3)
	{
		const double upper_bound = h2IonElasticSigmaVUpperBound();
		bool accepted = false;
		for (int attempt = 0; attempt < 512; ++attempt)
		{
			SampleIonVelocity(isotope);
			const double relative_speed = std::sqrt(
				Tools::sqr(V_[0] - ion_velocity[0]) +
				Tools::sqr(V_[1] - ion_velocity[1]) +
				Tools::sqr(V_[2] - ion_velocity[2]));
			const double sigma_v = h2IonElasticSigmaV(relative_speed);
			if (!(upper_bound > 0.) || sigma_v >= upper_bound ||
				Tools::Random() * upper_bound <= sigma_v)
			{
				accepted = true;
				break;
			}
		}
		if (!accepted)
			SampleIonVelocity(isotope);
	}
	else
	{
		SampleIonVelocity(isotope);
	}

	if (D2ElasticModel <= 1)
		return D2ElasticScatteringCosine(isotope);
	++elastic_h0_sample_events_;
	elastic_h0_sample_weight_ += diagnosticEventWeight();
	const double relative_speed = std::sqrt(
		Tools::sqr(V_[0] - ion_velocity[0]) +
		Tools::sqr(V_[1] - ion_velocity[1]) +
		Tools::sqr(V_[2] - ion_velocity[2]));
	H0ScatteringDiagnostic diagnostic;
	const double scattering_cosine =
		h2IonElasticScatteringCosine(
			relative_speed, mass_, ion_mass, &diagnostic);
	if (std::isfinite(scattering_cosine))
	{
		if (diagnostic.used_refined_bracket)
		{
			++elastic_h0_refined_bracket_events_;
			elastic_h0_refined_bracket_weight_ +=
				diagnosticEventWeight();
		}
		return scattering_cosine;
	}
	++elastic_h0_fallback_events_;
	elastic_h0_fallback_weight_ += diagnosticEventWeight();
	if (elastic_h0_fallback_events_ <= 16)
		std::cerr
			<< "H.0 elastic fallback: species=" << name_
			<< " reason=" << h0ScatteringFailureName(diagnostic.failure)
			<< " proton_lab_energy_eV="
			<< diagnostic.proton_lab_energy_eV
			<< " relative_energy_eV=" << diagnostic.relative_energy_eV
			<< " impact_parameter_bohr="
			<< diagnostic.impact_parameter_bohr
			<< " closest_approach_bohr="
			<< diagnostic.closest_approach_bohr
			<< " minimum_radicand=" << diagnostic.minimum_radicand
			<< '\n';
	return D2ElasticScatteringCosine(isotope);
}

void Particle::CalLambda()
{
	bool valid_plasma_cell =
		Zone_ < 6 &&
		XY_[0] >= 0 && XY_[0] < N_poloidal &&
		XY_[1] >= 0 && XY_[1] < N_radial;
	if (MeshMode == 3 && Zone_ < 6)
	{
		if (Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_ &&
			Grid4.if_in_plasmagrid(Tri_Index_) == 1)
		{
			XY_[0] = Grid4.b2_index(Tri_Index_, 0);
			XY_[1] = Grid4.b2_index(Tri_Index_, 1);
			valid_plasma_cell =
				XY_[0] >= 0 && XY_[0] < N_poloidal &&
				XY_[1] >= 0 && XY_[1] < N_radial;
		}
		else
		{
			valid_plasma_cell = false;
		}
	}
	const auto H3_energy_relative_to_ion_flow = [this](double parallel_flow)
	{
		return 0.5 * mass_ *
			   (Tools::sqr(V_[0] - parallel_flow * B[XY_[0]][XY_[1]][0]) +
				Tools::sqr(V_[1] - parallel_flow * B[XY_[0]][XY_[1]][1]) +
				Tools::sqr(V_[2] - parallel_flow * B[XY_[0]][XY_[1]][2])) /
			   qe;
	};
	const double test_particle_energy =
		0.5 * mass_ * (Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
	const auto ion_parallel_flow = [this](const std::vector<std::vector<double>> &flow)
	{
		if (XY_[0] < 0 || static_cast<std::size_t>(XY_[0]) >= flow.size())
			return 0.;
		if (XY_[1] < 0 || static_cast<std::size_t>(XY_[1]) >= flow[XY_[0]].size())
			return 0.;
		return flow[XY_[0]][XY_[1]];
	};
	const double H3_test_particle_energy = valid_plasma_cell
											   ? H3_energy_relative_to_ion_flow(ion_parallel_flow(ua_D_1))
											   : test_particle_energy;
	const double H3_test_particle_energy_H = valid_plasma_cell
												 ? H3_energy_relative_to_ion_flow(ion_parallel_flow(ua_H_1))
												 : test_particle_energy;
	const double H3_test_particle_energy_T = valid_plasma_cell
												 ? H3_energy_relative_to_ion_flow(ion_parallel_flow(ua_T_1))
												 : test_particle_energy;
#if 0
	const double CS_Vacuum = 0.;
	if (Zone_ < 6 && K_Vi == 1 && MeshMode == 3)
	{
		double Vtheta, Vphi, vel;
		if (K_H)
		{
					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_H_0_Tri[Tri_Index_], Hmass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_H_0_Tri[Tri_Index_]) / Hmass);
					V_H_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_H_0_Tri[Tri_Index_][0];
					V_H_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_H_0_Tri[Tri_Index_][1];
					V_H_0_now[2] = vel * cos(Vphi) + ua_H_0_Tri[Tri_Index_][2];

					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_H2_0_Tri[Tri_Index_], H2mass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_H2_0_Tri[Tri_Index_]) / H2mass);
					V_H2_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_H2_0_Tri[Tri_Index_][0];
					V_H2_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_H2_0_Tri[Tri_Index_][1];
					V_H2_0_now[2] = vel * cos(Vphi) + ua_H2_0_Tri[Tri_Index_][2];
		}
		if (K_D)
		{
					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_D_0_Tri[Tri_Index_], Dmass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_D_0_Tri[Tri_Index_]) / Dmass);
					V_D_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_D_0_Tri[Tri_Index_][0];
					V_D_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_D_0_Tri[Tri_Index_][1];
					V_D_0_now[2] = vel * cos(Vphi) + ua_D_0_Tri[Tri_Index_][2];

					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_D2_0_Tri[Tri_Index_], D2mass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_D2_0_Tri[Tri_Index_]) / D2mass);
					V_D2_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_D2_0_Tri[Tri_Index_][0];
					V_D2_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_D2_0_Tri[Tri_Index_][1];
					V_D2_0_now[2] = vel * cos(Vphi) + ua_D2_0_Tri[Tri_Index_][2];

		}
		if (K_T)
		{
					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_T_0_Tri[Tri_Index_], Tmass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_T_0_Tri[Tri_Index_]) / Tmass);
					V_T_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_T_0_Tri[Tri_Index_][0];
					V_T_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_T_0_Tri[Tri_Index_][1];
					V_T_0_now[2] = vel * cos(Vphi) + ua_T_0_Tri[Tri_Index_][2];

					Vtheta = 2 * pi * Tools::Random();
					Vphi = isotropicPolarAngle();
					// std::cout << Vtheta << '\t' << Vphi << '\t' << Vtheta / Vphi << endl;
					if (K_Maxwell == 1)
						vel = Tools::Maxwell(T_T2_0_Tri[Tri_Index_], T2mass);
					else if (K_Maxwell == 2)
						vel = sqrt((3.0 * qe * T_T2_0_Tri[Tri_Index_]) / T2mass);
					V_T2_0_now[0] = vel * sin(Vphi) * cos(Vtheta) + ua_T2_0_Tri[Tri_Index_][0];
					V_T2_0_now[1] = vel * sin(Vphi) * sin(Vtheta) + ua_T2_0_Tri[Tri_Index_][1];
					V_T2_0_now[2] = vel * cos(Vphi) + ua_T2_0_Tri[Tri_Index_][2];
		}
	}
#else
	const double CS_Vacuum = 0.;
#endif

	if (MeshMode == 1)
	{
		if (this == &H || this == &D || this == &T)
		{
			if (this == &H)
			{
				CX_[0].Set_V_relative(V_H_1_now[0], V_H_1_now[1], V_H_1_now[2], V_[0], V_[1], V_[2]);

				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					CX_DT_[0].Setcs_now(0);
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now());
				}
				else if (K_database == 2)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy, Ti[XY_[0]][XY_[1]]));
					CX_DT_[0].Setcs_now(0);
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now());
				}
			}
			else if (this == &D)
			{
				CX_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);

				if (K_DT)
					CX_DT_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);

				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					if (K_CX_DT)
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
					else
						CX_DT_[0].Setcs_now(0.);
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now());
				}
				else if (K_database == 2)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					if (K_Vi == 1)
					{
						CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(2),
																   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						if (K_CX_DT)
							CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2),
																	  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						else
							CX_DT_[0].Setcs_now(0.);
					}
					if (K_Vi == 2)
					{
						CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						if (K_CX_DT)
							CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						else
							CX_DT_[0].Setcs_now(0.);
					}
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now());
				}
			}
			else if (this == &T)
			{
				CX_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
				if (K_DT)
					CX_DT_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);

				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					if (K_CX_DT)
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
					else
						CX_DT_[0].Setcs_now(0.);
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now());
				}
				else if (K_database == 2)
				{
					if (K_Vi == 1)
					{
						CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(3),
																		   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						if (K_CX_DT)
							CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3),
																			  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						else
							CX_DT_[0].Setcs_now(0.);
					}
					Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
					if (K_Vi == 2)
					{
						CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						if (K_CX_DT)
							CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						else
							CX_DT_[0].Setcs_now(0.);
					}
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now());
				}
			}
		}
		else if (this == &H2 || this == &D2 || this == &T2)
		{
			if (this == &H2)
			{
				CX_[0].Set_V_relative(V_H_1_now[0], V_H_1_now[1], V_H_1_now[2], V_[0], V_[1], V_[2]);
				Ela_[0].Set_V_relative(V_H_1_now[0], V_H_1_now[1], V_H_1_now[2], V_[0], V_[1], V_[2]);

				Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
				Diss1_[0].Setcs_now(Diss1_[0].cs(XY_[0], XY_[1]));
				Diss2_[0].Setcs_now(Diss2_[0].cs(XY_[0], XY_[1]));
				CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
				Ela_[0].Setcs_now(n_H_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_H, Ti[XY_[0]][XY_[1]]));
				if (D2ElasticModel == 0)
					Ela_[0].Setcs_now(0.);
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() + CX_[0].cs_now() + Ela_[0].cs_now());
			}
			else if (this == &D2)
			{
				CX_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);
				Ela_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);
				if (K_DT)
				{
					CX_DT_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
					Ela_DT_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
				}

				Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
				Diss1_[0].Setcs_now(Diss1_[0].cs(XY_[0], XY_[1]));
				Diss2_[0].Setcs_now(Diss2_[0].cs(XY_[0], XY_[1]));
				if (K_Vi == 1)
				{
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(2),
															   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
					if (K_DT)
					{
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
						Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2),
																	  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					}
				}
				if (K_Vi == 2)
				{
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
					if (K_DT)
					{
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
						Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					}
				}
				if (!K_DT)
				{
					CX_DT_[0].Setcs_now(0.0);
					Ela_DT_[0].Setcs_now(0.0);
				}
				if (D2ElasticModel == 0)
				{
					Ela_[0].Setcs_now(0.);
					Ela_DT_[0].Setcs_now(0.);
				}
				DS_[1][0].Setcs_now(DS_[1][0].cs(XY_[0], XY_[1]));
				DS_[1][1].Setcs_now(DS_[1][1].cs(XY_[0], XY_[1]));
				DS_[1][2].Setcs_now(DS_[1][2].cs(XY_[0], XY_[1]));
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() + CX_[0].cs_now() + Ela_[0].cs_now() + CX_DT_[0].cs_now() + Ela_DT_[0].cs_now());
			}
			else if (this == &T2)
			{
				CX_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
				Ela_[0].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
				if (K_DT)
				{
					CX_DT_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);
					Ela_DT_[0].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);
				}

				Ion_[0].Setcs_now(Ion_[0].cs(XY_[0], XY_[1]));
				Diss1_[0].Setcs_now(Diss1_[0].cs(XY_[0], XY_[1]));
				Diss2_[0].Setcs_now(Diss2_[0].cs(XY_[0], XY_[1]));
				if (K_Vi == 1)
				{
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(3),
															   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
					if (K_DT)
					{
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
						Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3),
																	  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					}
				}
				if (K_Vi == 2)
				{
					CX_[0].Setcs_now(CX_[0].cs(XY_[0], XY_[1]));
					Ela_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					if (K_DT)
					{
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(XY_[0], XY_[1]));
						Ela_DT_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
					}
				}
				if (!K_DT)
				{
					CX_DT_[0].Setcs_now(0.0);
					Ela_DT_[0].Setcs_now(0.0);
				}
				if (D2ElasticModel == 0)
				{
					Ela_[0].Setcs_now(0.);
					Ela_DT_[0].Setcs_now(0.);
				}
				DS_[1][0].Setcs_now(DS_[1][0].cs(XY_[0], XY_[1]));
				DS_[1][1].Setcs_now(DS_[1][1].cs(XY_[0], XY_[1]));
				DS_[1][2].Setcs_now(DS_[1][2].cs(XY_[0], XY_[1]));
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() + CX_[0].cs_now() + Ela_[0].cs_now() + CX_DT_[0].cs_now() + Ela_DT_[0].cs_now());
			}
		}
	}
	else if (MeshMode == 3)
	{
		if (Zone_ >= 6 || !valid_plasma_cell)
		{
			Ion_[0].Setcs_now(0.);
			CX_[0].Setcs_now(0.);
			CX_DT_[0].Setcs_now(0.);
			if (this == &H2 || this == &D2 || this == &T2)
			{
				Ela_[0].Setcs_now(0.);
				Ela_DT_[0].Setcs_now(0.);
				Diss1_[0].Setcs_now(0.);
				Diss2_[0].Setcs_now(0.);
			}

			const bool valid_triangle = Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_;
			if (K_NNCs && valid_triangle)
			{
				if (this == &H || this == &H2)
				{
					R_with_H_[0].Set_V_relative(V_H_0_now[0], V_H_0_now[1], V_H_0_now[2], V_[0], V_[1], V_[2]);
					R_with_H2_[0].Set_V_relative(V_H2_0_now[0], V_H2_0_now[1], V_H2_0_now[2], V_[0], V_[1], V_[2]);
				}
				else if (this == &D || this == &D2)
				{
					R_with_H_[0].Set_V_relative(V_D_0_now[0], V_D_0_now[1], V_D_0_now[2], V_[0], V_[1], V_[2]);
					R_with_H2_[0].Set_V_relative(V_D2_0_now[0], V_D2_0_now[1], V_D2_0_now[2], V_[0], V_[1], V_[2]);
				}
				else if (this == &T || this == &T2)
				{
					R_with_H_[0].Set_V_relative(V_T_0_now[0], V_T_0_now[1], V_T_0_now[2], V_[0], V_[1], V_[2]);
					R_with_H2_[0].Set_V_relative(V_T2_0_now[0], V_T2_0_now[1], V_T2_0_now[2], V_[0], V_[1], V_[2]);
				}
				R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
				R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
			}
			else
			{
				R_with_H_[0].Setcs_now(0.);
				R_with_H2_[0].Setcs_now(0.);
			}

			const double neutral_collision_rate =
				R_with_H_[0].cs_now() + R_with_H2_[0].cs_now();
			lambda_now_ = neutral_collision_rate > 0.
							  ? 1. / neutral_collision_rate
							  : std::numeric_limits<double>::infinity();
			return;
		}

		if (this == &H || this == &D || this == &T)
		{
			if (this == &H)
			{
				CX_[0].Set_V_relative(V_H_1_now[0], V_H_1_now[1], V_H_1_now[2], V_[0], V_[1], V_[2]);
				if (K_NNCs)
				{
					R_with_H_[0].Set_V_relative(V_H_0_now[0], V_H_0_now[1], V_H_0_now[2], V_[0], V_[1], V_[2]);
					R_with_H2_[0].Set_V_relative(V_H2_0_now[0], V_H2_0_now[1], V_H2_0_now[2], V_[0], V_[1], V_[2]);

					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}
				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
					CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
					CX_DT_[0].Setcs_now(CS_Vacuum);
				}
				else if (K_database == 2)
				{
					if (Zone_ < 6)
					{
						Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
						CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy, Ti[XY_[0]][XY_[1]]));
						CX_DT_[0].Setcs_now(CS_Vacuum);
					}
					else
					{
						Ion_[0].Setcs_now(CS_Vacuum);
						CX_[0].Setcs_now(CS_Vacuum);
						CX_DT_[0].Setcs_now(CS_Vacuum);
					}
				}
				lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
			}
			else if (this == &D)
			{
				if (K_NNCs)
				{
					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}

				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
					CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
					if (K_CX_DT)
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
					else
						CX_DT_[0].Setcs_now(CS_Vacuum);
				}
				else if (K_database == 2)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
					if (K_Vi == 1)
					{
						if (Zone_ < 6)
						{
							CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(2),
																	   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
							if (K_CX_DT)
								CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2),
																			  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
							else
								CX_DT_[0].Setcs_now(CS_Vacuum);
						}
						else
						{
							CX_[0].Setcs_now(CS_Vacuum);
							CX_DT_[0].Setcs_now(CS_Vacuum);
						}
					}
					if (K_Vi == 2)
					{
						if (Zone_ < 6)
						{
							CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
							if (K_CX_DT)
								CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
							else
								CX_DT_[0].Setcs_now(CS_Vacuum);
						}
						else
						{
							CX_[0].Setcs_now(CS_Vacuum);
							CX_DT_[0].Setcs_now(CS_Vacuum);
						}
					}
				}
				lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
			}
			else if (this == &T)
			{
				if (K_NNCs)
				{
					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}
				if (K_database == 1)
				{
					Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
					CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
					if (K_CX_DT)
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
					else
						CX_DT_[0].Setcs_now(CS_Vacuum);
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
				}
				else if (K_database == 2)
				{
					if (Zone_ < 6)
					{
						if (K_Vi == 1)
						{
							CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(3),
																			   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
							if (K_CX_DT)
								CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3),
																				  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
							else
								CX_DT_[0].Setcs_now(CS_Vacuum);
						}
						else if (K_Vi == 2)
						{
							CX_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
							if (K_CX_DT)
								CX_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R3_1_8_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
							else
								CX_DT_[0].Setcs_now(CS_Vacuum);
						}
					}
					else
					{
						CX_[0].Setcs_now(CS_Vacuum);
						CX_DT_[0].Setcs_now(CS_Vacuum);
					}
					lambda_now_ = 1. / (Ion_[0].cs_now() + CX_[0].cs_now() + CX_DT_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
				}
			}
		}
		else if (this == &H2 || this == &D2 || this == &T2)
		{
			if (this == &H2)
			{
				Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
				Diss1_[0].Setcs_now(Diss1_[0].cs(Tri_Index_));
				Diss2_[0].Setcs_now(Diss2_[0].cs(Tri_Index_));
				CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
				Ela_[0].Setcs_now(n_H_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_H, Ti[XY_[0]][XY_[1]]));
				if (D2ElasticModel == 0)
					Ela_[0].Setcs_now(0.);
				if (K_NNCs)
				{
					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() + CX_[0].cs_now() + Ela_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
			}
			else if (this == &D2)
			{
				Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
				Diss1_[0].Setcs_now(Diss1_[0].cs(Tri_Index_));
				Diss2_[0].Setcs_now(Diss2_[0].cs(Tri_Index_));
				if (K_NNCs)
				{
					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}
				if (Zone_ < 6)
				{
					if (K_Vi == 1)
					{
						CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
						Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(2),
																   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						if (K_DT)
						{
							CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
							Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2),
																		  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						}
					}
					if (K_Vi == 2)
					{
						CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
						Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(2), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					}
				}
				else
				{
					CX_[0].Setcs_now(CS_Vacuum);
					CX_DT_[0].Setcs_now(CS_Vacuum);
					Ela_[0].Setcs_now(CS_Vacuum);
					Ela_DT_[0].Setcs_now(CS_Vacuum);
				}
				if (!K_DT)
				{
					CX_DT_[0].Setcs_now(0.0);
					Ela_DT_[0].Setcs_now(0.0);
				}
				if (D2ElasticModel == 0)
				{
					Ela_[0].Setcs_now(0.);
					Ela_DT_[0].Setcs_now(0.);
				}
				DS_[1][0].Setcs_now(DS_[1][0].cs(Tri_Index_));
				DS_[1][1].Setcs_now(DS_[1][1].cs(Tri_Index_));
				DS_[1][2].Setcs_now(DS_[1][2].cs(Tri_Index_));
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() +
									CX_[0].cs_now() + Ela_[0].cs_now() + CX_DT_[0].cs_now() + Ela_DT_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
			}
			else if (this == &T2)
			{
				Ion_[0].Setcs_now(Ion_[0].cs(Tri_Index_));
				Diss1_[0].Setcs_now(Diss1_[0].cs(Tri_Index_));
				Diss2_[0].Setcs_now(Diss2_[0].cs(Tri_Index_));
				if (K_NNCs)
				{
					R_with_H_[0].Setcs_now(R_with_H_[0].cs(Tri_Index_));
					R_with_H2_[0].Setcs_now(R_with_H2_[0].cs(Tri_Index_));
				}
				else
				{
					R_with_H_[0].Setcs_now(0);
					R_with_H2_[0].Setcs_now(0);
				}
				if (Zone_ < 6)
				{
					if (K_Vi == 1)
					{
						CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
						Ela_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(3),
																   Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
						Ela_DT_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3),
																	  Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
					}
					if (K_Vi == 2)
					{
						CX_[0].Setcs_now(CX_[0].cs(Tri_Index_));
						CX_DT_[0].Setcs_now(CX_DT_[0].cs(Tri_Index_));
						Ela_[0].Setcs_now(n_T_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy_T * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(3)));
						Ela_DT_[0].Setcs_now(n_D_1[XY_[0]][XY_[1]] * R0_3T_H3.cal(H3_test_particle_energy * isotopeMassScale(3), Ti[XY_[0]][XY_[1]] * isotopeMassScale(2)));
					}
				}
				else
				{
					CX_[0].Setcs_now(CS_Vacuum);
					CX_DT_[0].Setcs_now(CS_Vacuum);
					Ela_[0].Setcs_now(CS_Vacuum);
					Ela_DT_[0].Setcs_now(CS_Vacuum);
				}
				if (!K_DT)
				{
					CX_DT_[0].Setcs_now(0.0);
					Ela_DT_[0].Setcs_now(0.0);
				}
				if (D2ElasticModel == 0)
				{
					Ela_[0].Setcs_now(0.);
					Ela_DT_[0].Setcs_now(0.);
				}
				DS_[1][0].Setcs_now(DS_[1][0].cs(Tri_Index_));
				DS_[1][1].Setcs_now(DS_[1][1].cs(Tri_Index_));
				DS_[1][2].Setcs_now(DS_[1][2].cs(Tri_Index_));
				lambda_now_ = 1. / (Ion_[0].cs_now() + Diss1_[0].cs_now() + Diss2_[0].cs_now() +
									CX_[0].cs_now() + Ela_[0].cs_now() + CX_DT_[0].cs_now() + Ela_DT_[0].cs_now() + R_with_H_[0].cs_now() + R_with_H2_[0].cs_now());
			}
		}
	}
}

/// @brief calculate the trace of the Particle
/// @param tag 0 for collision in this grid, 1 for no collision in the grid
void Particle::Caltrace()
{
	/*if (!Grid1.IfinIndex1(XY_[0], XY_[1], X_[0], X_[1]))
	{
		std::cout << name_ + ": " << X_[0] << "," << X_[1] << " " << X_new_[0] << "," << X_new_[1] << " " << XY_[0] << "," << XY_[1] << endl;
		std::cout << "the X is not in the XY in Caltrace() of Particle.cpp have some problem.";
		std::cout << endl;
	}*/
	int FindIt = 0;
	boundary_start_ = 0;
	IfColl_ = 1;
	double secx, secy, distance;
	// judge if the particle cross through the first boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 1), &secx, &secy))
	{
		if (!Tools::PointandLine(Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 1), X_new_[0], X_new_[1]))
		{
			FindIt = 1;
			boundary_start_ = 1;
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = (X_new_[0] - X_[0]) / V_[0];
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_)
				{
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 1 in Caltrace()" << endl;
						pause();
					}
					dt_trace_ = -dt_trace_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}
				}
			}

			NumParStat();
			n_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 0)] += Weight_ * NumPar_now;
			T_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 0)] += Tn_ * Weight_ * NumPar_now;
			if (XY_[1] == 1)
			{
				if (XY_[0] < 25 || XY_[0] > 72)
				{
					if (XY_[0] < 12)
						FT_.accumulate(0, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					else if (XY_[0] < 25)
						FT_.accumulate(1, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] > 84)
						FT_.accumulate(7, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					else if (XY_[0] > 75)
						FT_.accumulate(6, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = -1;
					XY_[1] = -1;
					Zone_ = 6;
					IfColl_ = 0;
					for (int i = 0; i < Grid1.PLasma_Grid_Boundry_num(); i++)
					{
						const auto &bounds = Grid1.PlasmaBoundaryBounds(i);
						if (X_[0] >= bounds[0] && X_[0] <= bounds[1] && X_[1] >= bounds[2] && X_[1] <= bounds[3])
						{
							AddPlasmaBoundaryEro(i);
							break;
						}
					}
				}
				else
				{
					IfFlightOut_ = 1;
					InterscePoint[0][0] = 0;
					InterscePoint[0][1] = X_[0];
					InterscePoint[0][2] = X_[1];
					for (int i = 0; i < Grid1.Core_Boundry_num(); i++)
					{
						const auto &bounds = Grid1.CoreBoundaryBounds(i);
						if (X_[0] >= bounds[0] && X_[0] <= bounds[1] && X_[1] >= bounds[2] && X_[1] <= bounds[3])
						{
							InterscePoint[0][3] = i;
							break;
						}
					}
					InterscePoint[0][4] = 18;

					boundary_start_ = 0;
					XY_[0] = -1;
					XY_[1] = -1;
					Zone_ = 1;
					IfColl_ = 0;
				}
			}
			else
			{
				if (XY_[1] == 19)
				{
					if (XY_[0] < 25)
					{
						Zone_ = 4;
					}
					else if (XY_[0] > 72)
					{
						Zone_ = 5;
					}
					else
					{
						Zone_ = 2;
					}
				}
				XY_[0] = XY_[0];
				XY_[1] = XY_[1] - 1;
			}
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (K_test1)
			{
				std::cout << FindIt << "(after): " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
				std::cout << "boundary_start: " << boundary_start_ << endl;
			}
			return;
		}
	}

	// judge if the particle cross through the second boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 1), &secx, &secy))
	{
		if (!Tools::PointandLine(Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(1, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 1), X_new_[0], X_new_[1]))
		{
			FindIt = 2;
			if (K_test1)
			{
				std::cout << FindIt << ": " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
			}
			boundary_start_ = 2;
			IfColl_ = 0;
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = (X_new_[0] - X_[0]) / V_[0];
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_)
				{
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 2 in Caltrace()" << endl;
						pause();
					}
					dt_trace_ = -dt_trace_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}
				}
			}
			NumParStat();
			n_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 1)] += Weight_ * NumPar_now;
			T_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 1)] += Tn_ * Weight_ * NumPar_now;

			if (XY_[0] == poloidalLastIndex())
			{
				IfFlightOut_ = 7;
				boundary_start_ = 0;
				IfColl_ = 0;

				InterscePoint[0][0] = 0;
				InterscePoint[0][1] = secx;
				InterscePoint[0][2] = secy;
				InterscePoint[0][3] = XY_[1] + N_radial;
				InterscePoint[0][4] = 1;

				XY_[0] = -1;
				XY_[1] = -1;
				Zone_ = 7;
			}
			else
			{
				if (XY_[1] < N_radial / 2 && XY_[0] == 72)
				{
					FT_.accumulate(5, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = 25;
				}
				else if (XY_[1] < N_radial / 2 && XY_[0] == 24)
				{
					FT_.accumulate(1, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = 73;
					Zone_ = 5;
				}
				else
				{
					if (XY_[0] == 12)
						FT_.accumulate(0, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[1] >= 19 && XY_[0] == 24)
						FT_.accumulate(1, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 32)
						FT_.accumulate(2, 3, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 48)
						FT_.accumulate(3, 4, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 64)
						FT_.accumulate(4, 5, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[1] >= 19 && XY_[0] == 72)
						FT_.accumulate(5, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 84)
						FT_.accumulate(6, 7, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);

					XY_[0] = XY_[0] + 1;
				}
				// XY_[1] = XY_[1];
			}
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (K_test1)
			{
				std::cout << FindIt << "(after): " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
				std::cout << "boundary_start: " << boundary_start_ << endl;
			}
			return;
		}
	}

	// judge if the particle cross through the third boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 1), &secx, &secy))
	{
		if (!Tools::PointandLine(Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(2, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 1), X_new_[0], X_new_[1]))
		{
			FindIt = 3;
			if (K_test1)
			{
				std::cout << FindIt << ": " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
			}
			IfColl_ = 0;
			boundary_start_ = 3;
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = (X_new_[0] - X_[0]) / V_[0];
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_)
				{
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 3 in Caltrace()" << endl;
						pause();
					}
					dt_trace_ = -dt_trace_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}
				}
			}
			NumParStat();
			n_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 2)] += Weight_ * NumPar_now;
			T_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 2)] += Tn_ * Weight_ * NumPar_now;

			if (XY_[1] == radialLastIndex())
			{
				if (XY_[0] < 12)
					FT_.accumulate(0, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 24)
					FT_.accumulate(1, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 32)
					FT_.accumulate(2, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 48)
					FT_.accumulate(3, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 64)
					FT_.accumulate(4, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 72)
					FT_.accumulate(5, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else if (XY_[0] < 84)
					FT_.accumulate(6, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				else
					FT_.accumulate(7, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
				XY_[0] = -1;
				XY_[1] = -1;
				Zone_ = 6;
				IfColl_ = 0;
				for (int i = 0; i < Grid1.PLasma_Grid_Boundry_num(); i++)
				{
					const auto &bounds = Grid1.PlasmaBoundaryBounds(i);
					if (X_[0] >= bounds[0] && X_[0] <= bounds[1] && X_[1] >= bounds[2] && X_[1] <= bounds[3])
					{
						AddPlasmaBoundaryEro(i);
						break;
					}
				}
			}
			else
			{
				if (XY_[1] == 18)
				{
					Zone_ = 3;
				}
				XY_[1] = XY_[1] + 1;
				XY_[0] = XY_[0];
			}
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (K_test1)
			{
				std::cout << FindIt << "(after): " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
				std::cout << "boundary_start: " << boundary_start_ << endl;
			}
			return;
		}
	}

	// judge if the particle cross through the third boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 1), &secx, &secy))
	{
		if (!Tools::PointandLine(Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(3, 1), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 0), Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 1), X_new_[0], X_new_[1]))
		{
			FindIt = 4;
			if (K_test1)
			{
				std::cout << FindIt << ": " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
			}
			IfColl_ = 0;
			boundary_start_ = 4;
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = (X_new_[0] - X_[0]) / V_[0];
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{ // Rand_flight_ > d_flight_
				if (Rand_flight_ > d_flight_)
				{
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 4 in Caltrace()" << endl;
						pause();
					}
					dt_trace_ = -dt_trace_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}
				}
			}
			NumParStat();
			n_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 3)] += Weight_ * NumPar_now;
			T_Flux_Grid_[fluxGridIndex(XY_[0], XY_[1], 3)] += Tn_ * Weight_ * NumPar_now;

			if (XY_[0] == 1)
			{
				IfColl_ = 0;
				IfFlightOut_ = 7;
				boundary_start_ = 0;
				InterscePoint[0][0] = 0;
				InterscePoint[0][1] = X_new_[0];
				InterscePoint[0][2] = X_new_[1];
				InterscePoint[0][3] = XY_[1];
				InterscePoint[0][4] = 1;

				XY_[0] = -1;
				XY_[1] = -1;
				Zone_ = 7;
			}
			else
			{
				if (XY_[1] < N_radial / 2 && XY_[0] == 25)
				{
					FT_.accumulate(2, 5, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = 72;
				}
				else if (XY_[1] < N_radial / 2 && XY_[0] == 73)
				{
					FT_.accumulate(6, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = 24;
					Zone_ = 4;
				}
				else
				{
					if (XY_[0] == 13)
						FT_.accumulate(1, 0, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[1] >= 19 && XY_[0] == 25)
						FT_.accumulate(2, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 33)
						FT_.accumulate(3, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 49)
						FT_.accumulate(4, 3, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 65)
						FT_.accumulate(5, 4, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[1] >= 19 && XY_[0] == 73)
						FT_.accumulate(6, 5, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					if (XY_[0] == 85)
						FT_.accumulate(7, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
					XY_[0] = XY_[0] - 1;
				}
				XY_[1] = XY_[1];
			}
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (K_test1)
			{
				std::cout << FindIt << "(after): " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
				std::cout << "boundary_start: " << boundary_start_ << endl;
			}
			return;
		}
	}

	if (!FindIt)
	{
		if (K_test1)
		{
			std::cout << FindIt << "(no)): " << X_[0] << ',' << X_[1] << " " << X_new_[0] << ',' << X_new_[1] << " " << secx << ',' << secy << endl;
			std::cout << "boundary_start: " << boundary_start_ << endl;
		}
		IfColl_ = 1;
		boundary_start_ = 0;
		dt_trace_ = dt_;
		d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
		if (K_flight == 1)
		{ // Rand_flight_ > d_flight_
			if (Rand_flight_ > d_flight_)
			{
				IfColl_ = 1;
				boundary_start_ = 0;
				/*if (this == &D2)
					std::cout << "dt_trace5: " << dt_trace_ << " ";*/
				if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
				{
					std::cout << "error 5 in Caltrace()" << endl;
					pause();
				}
				dt_trace_ = -dt_trace_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
				/*if (!Grid1.IfinIndex1(XY_[0], XY_[1], X_new_[0], X_new_[1]))
				{
					std::cout << name_ + ": " << X_[0] << "," << X_[1] << " " << X_new_[0] << "," << X_new_[1] << endl;
					std::cout << "the Caltrace() in Particle.cpp have some problem.";
					std::cout << endl;
				}*/
				/*if (this == &D2)
					std::cout << dt_trace_ << endl;*/
				for (int i = 0; i < 3; i++)
				{
					X_new_[i] = X_[i] + V_[i] * dt_trace_;
				}
				NumParStat();
				return;
			}
			else
			{
				// std::cout << "no collision: " << Rand_flight_ << " " << d_flight_ << endl;
				IfColl_ = 0;
			}
		}
		//  std::cout << "IfColl: " << IfColl_ << endl;
		NumParStat();
	}
}

/// @brief calculate the trace of the Particle in triangle mesh
/// @param tag 0 for collision in this grid, 1 for no collision in the grid
void Particle::Caltrace_Tri()
{
	if (!std::isfinite(X_[0]) || !std::isfinite(X_[1]) || !std::isfinite(X_new_[0]) || !std::isfinite(X_new_[1]) ||
		!std::isfinite(dt_) || dt_ <= 0.)
	{
		RecordCxFate(HighEnergyCxFate::NumericalLoss);
		++caltrace_invalid_loss_events_;
		caltrace_invalid_loss_weight_ += diagnosticEventWeight();
		std::cerr << "Caltrace_Tri invalid state: name=" << name_
				  << " charge=" << Charge_
				  << " zone=" << Zone_
				  << " tri=" << Tri_Index_
				  << " x=" << X_[0] << "," << X_[1]
				  << " x_new=" << X_new_[0] << "," << X_new_[1]
				  << " dt=" << dt_
				  << std::endl;
		IfColl_ = 0;
		boundary_start_ = 0;
		IfFlightOut_ = 7;
		Zone_ = 7;
		Weight_ = 0.;
		return;
	}
	/*if (!Grid4.Ifingrid(Tri_Index_, X_[0], X_[1]))
	{
		std::cout << "ni zai na?" << endl;
		pause();
	}*/
	if (Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_ &&
		!Grid4.Ifingrid(Tri_Index_, X_[0], X_[1]))
	{
		int tri = findTriangleContainingPoint(X_[0], X_[1]);
		if (tri < 0 && nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]))
			tri = Tri_Index_;
		if (tri >= 0)
		{
			Tri_Index_ = tri;
			if (Zone_ < 6 && Grid4.if_in_plasmagrid(Tri_Index_) == 1)
			{
				XY_[0] = Tri_B2_[Tri_Index_][0];
				XY_[1] = Tri_B2_[Tri_Index_][1];
			}
			else if (Zone_ >= 6)
			{
				XY_[0] = -1;
				XY_[1] = -1;
			}
			for (int i = 0; i < 3; ++i)
				X_new_[i] = X_[i] + V_[i] * dt_;
		}
	}
	bool Track_test = 0;
	if (Track_test)
	{
		std::cout << "tiaoshi1: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
		std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
		std::cout << Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].r << ", " << Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].z << ", " << Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].r << ", " << Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].z << endl;
	}
	int true_wall_index = -1;
	double true_wall_x = 0.;
	double true_wall_y = 0.;
	double true_wall_fraction = 0.;
	std::vector<BacksideWallCrossing> backside_crossings;
	if (earliestWallHitInTri(Tri_Index_, X_[0], X_[1], X_new_[0], X_new_[1],
							 V_[0], V_[1], true_wall_index, true_wall_x,
							 true_wall_y, true_wall_fraction, backside_crossings))
	{
		for (const BacksideWallCrossing &crossing : backside_crossings)
			RecordWallSideImpact(crossing.wall, 0);
		X_new_[0] = true_wall_x;
		X_new_[1] = true_wall_y;
		dt_trace_ = dt_ * true_wall_fraction;
		d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
		if (K_flight == 1 && Rand_flight_ > d_flight_)
		{
			IfColl_ = 1;
			boundary_start_ = 0;
			const double previous_d_flight = d_flight_ / exp(-dt_trace_ / dt_);
			if (log(Rand_flight_ / previous_d_flight) < -1)
			{
				std::cout << "error true wall in Caltrace_Tri()" << endl;
				pause();
			}
			dt_trace_ = -dt_ * log(Rand_flight_ / previous_d_flight);
			for (int i = 0; i < 3; i++)
				X_new_[i] = X_[i] + V_[i] * dt_trace_;
			NumParStat();
			return;
		}

		IfColl_ = 0;
		boundary_start_ = 0;
		IfFlightOut_ = 7;
		NeutralFluxStatistics(2, 1);
		NumParStat();
		InterscePoint[0][0] = 0;
		InterscePoint[0][1] = true_wall_x;
		InterscePoint[0][2] = true_wall_y;
		InterscePoint[0][3] = true_wall_index;
		InterscePoint[0][4] = 11;
		InterscePoint[0][5] = 0;
		Zone_ = 7;
		return;
	}
	for (const BacksideWallCrossing &crossing : backside_crossings)
		RecordWallSideImpact(crossing.wall, 0);
	int FindIt = 0;
	boundary_start_ = 0;
	IfColl_ = 1;
	double secx, secy, distance;
	// judge if the particle cross through the FIRST boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].z, &secx, &secy))
	{
		if (!Tools::PointandLine(Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].z, X_new_[0], X_new_[1]))
		{
			FindIt = 1;
			boundary_start_ = 1;
			const double trace_fraction = segmentFraction(X_[0], X_[1], X_new_[0], X_new_[1], secx, secy);
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = dt_ * trace_fraction;
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_) // collision occur
				{
					if (Track_test)
					{
						std::cout << "tiaoshi2: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 1 in Caltrace_Tri()" << endl;
						pause();
					}
					dt_trace_ = -dt_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					if (Track_test)
					{
						std::cout << "tiaoshi6: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}

					NumParStat();
					if (Grid4.lines_info(Tri_Index_, 0) == 0) // next
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[0];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						NeutralFluxStatistics(5, 1);
					}
					else if (Grid4.lines_info(Tri_Index_, 0) == -1 || Grid4.lines_info(Tri_Index_, 0) == -2)
					{
						EnterAdditionalCell(Grid4.lines_info(Tri_Index_, 0));
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 0) == 1) // Core Boundary
					{
						NeutralFluxStatistics(4, 1);
						IfFlightOut_ = 1;
						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = XY_[0] - 24;
						InterscePoint[0][4] = 18;
						InterscePoint[0][5] = 0;

						boundary_start_ = 0;
						Tri_Index_ = -1;
						Zone_ = 1;
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 0) == 2) // Plasma Boundary
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[0];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						if (Zone_ < 6)
						{
							Zone_ = 6;
							NeutralFluxStatistics(1, 1);
						}
						else if (Zone_ >= 6)
						{
							Zone_ = 5;
							NeutralFluxStatistics(1, 1);
						}
					}
					else if (Grid4.lines_info(Tri_Index_, 0) == 3 || Grid4.lines_info(Tri_Index_, 0) == 4) // Inner Target or Outer Target
					{
						IfFlightOut_ = 7;
						boundary_start_ = 0;
						IfColl_ = 0;
						NeutralFluxStatistics(3, 1);

						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = resolveTargetIndex(
							Tri_Index_, Grid4.lines_info(Tri_Index_, 0),
							secx, secy, XY_[1]);
						InterscePoint[0][4] = 1;
						InterscePoint[0][5] = 0;
						Zone_ = 7;
						return;
					}

					if (Track_test)
					{
						std::cout << "New index: " << Tri_Index_ << endl;
					}
					if (Zone_ < 6)
					{
						XY_[0] = Tri_B2_[Tri_Index_][0];
						XY_[1] = Tri_B2_[Tri_Index_][1];
					}
					else
					{
						XY_[0] = -1;
						XY_[1] = -1;
					}
					return;
				}
			}
		}
		else
		{
			if (Track_test)
				std::cout << "1weicengchuqu?" << endl;
		}
	}

	// judge if the particle cross through the SECOND boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].z, &secx, &secy))
	{
		if (!Tools::PointandLine(Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[1]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].z, X_new_[0], X_new_[1]))
		{
			FindIt = 1;
			boundary_start_ = 2;
			const double trace_fraction = segmentFraction(X_[0], X_[1], X_new_[0], X_new_[1], secx, secy);
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = dt_ * trace_fraction;
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_)
				{
					if (Track_test)
					{
						std::cout << "tiaoshi3: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 2 in Caltrace_Tri()" << endl;
						pause();
					}
					dt_trace_ = -dt_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					if (Track_test)
					{
						std::cout << "tiaoshi7: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}

					NumParStat();
					if (Grid4.lines_info(Tri_Index_, 1) == 0) // next
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[3];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						NeutralFluxStatistics(5, 1);
					}
					else if (Grid4.lines_info(Tri_Index_, 1) == -1 || Grid4.lines_info(Tri_Index_, 1) == -2)
					{
						EnterAdditionalCell(Grid4.lines_info(Tri_Index_, 1));
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 1) == 1) // Core Boundary
					{
						NeutralFluxStatistics(4, 1);
						IfFlightOut_ = 1;
						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = XY_[0] - 24;
						InterscePoint[0][4] = 18;
						InterscePoint[0][5] = 1;

						boundary_start_ = 0;
						XY_[0] = -1;
						XY_[1] = -1;
						Tri_Index_ = -1;
						Zone_ = 1;
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 1) == 2) // Plasma Boundary
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[3];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						if (Zone_ < 6)
						{
							Zone_ = 6;
							NeutralFluxStatistics(1, 1);
						}
						else if (Zone_ >= 6)
						{
							Zone_ = 5;
							NeutralFluxStatistics(1, 2);
						}
					}
					else if (Grid4.lines_info(Tri_Index_, 1) == 3 || Grid4.lines_info(Tri_Index_, 1) == 4) // Inner Target or Outer Target
					{
						IfFlightOut_ = 7;
						boundary_start_ = 0;
						IfColl_ = 0;
						NeutralFluxStatistics(3, 1);

						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = resolveTargetIndex(
							Tri_Index_, Grid4.lines_info(Tri_Index_, 1),
							secx, secy, XY_[1]);
						InterscePoint[0][4] = 1;
						InterscePoint[0][5] = 1;
						Zone_ = 7;
						return;
					}

					if (Track_test)
					{
						std::cout << "New index: " << Tri_Index_ << endl;
					}
					if (Zone_ < 6)
					{
						XY_[0] = Tri_B2_[Tri_Index_][0];
						XY_[1] = Tri_B2_[Tri_Index_][1];
					}
					else
					{
						XY_[0] = -1;
						XY_[1] = -1;
					}
					return;
				}
			}
		}
		else
		{
			if (Track_test)
				std::cout << "2weicengchuqu?" << endl;
		}
	}

	// judge if the particle cross through the THIRD boundry of grid
	if (!FindIt && Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1], Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].z, &secx, &secy))
	{
		if (!Tools::PointandLine(Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[2]].z, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].r, Grid4.nodes_[Grid4.tris_[Tri_Index_].v[0]].z, X_new_[0], X_new_[1]))
		{
			FindIt = 1;
			boundary_start_ = 3;
			const double trace_fraction = segmentFraction(X_[0], X_[1], X_new_[0], X_new_[1], secx, secy);
			X_new_[0] = secx;
			X_new_[1] = secy;
			dt_trace_ = dt_ * trace_fraction;
			d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
			if (K_flight == 1)
			{
				if (Rand_flight_ > d_flight_)
				{
					if (Track_test)
					{
						std::cout << "tiaoshi4: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 1;
					boundary_start_ = 0;
					if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
					{
						std::cout << "error 3 in Caltrace_Tri()" << endl;
						pause();
					}
					dt_trace_ = -dt_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
					/*if (this == &D2)
						std::cout << "dt_trace4: " << dt_trace_ << endl;*/
					for (int i = 0; i < 3; i++)
					{
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					}
					NumParStat();
					return;
				}
				else
				{
					if (Track_test)
					{
						std::cout << "tiaoshi8: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
						std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
					}
					IfColl_ = 0;
					if (dt_ < 0)
					{
						std::cout << "dt < 0" << endl;
						exit(0);
					}

					NumParStat();
					if (Grid4.lines_info(Tri_Index_, 2) == 0) // next
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[6];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						NeutralFluxStatistics(5, 1);
					}
					else if (Grid4.lines_info(Tri_Index_, 2) == -1 || Grid4.lines_info(Tri_Index_, 2) == -2)
					{
						EnterAdditionalCell(Grid4.lines_info(Tri_Index_, 2));
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 2) == 1) // Core Boundary
					{
						NeutralFluxStatistics(4, 1);
						IfFlightOut_ = 1;
						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = XY_[0] - 24;
						InterscePoint[0][4] = 18;
						InterscePoint[0][5] = 2;

						boundary_start_ = 0;
						XY_[0] = -1;
						XY_[1] = -1;
						Tri_Index_ = -1;
						Zone_ = 1;
						return;
					}
					else if (Grid4.lines_info(Tri_Index_, 2) == 2) // Plasma Boundary
					{
						Tri_Index_ = Grid4.tris_[Tri_Index_].neigh[6];
						nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
						if (Zone_ < 6)
						{
							Zone_ = 6;
							NeutralFluxStatistics(1, 1);
						}
						else if (Zone_ >= 6)
						{
							Zone_ = 5;
							NeutralFluxStatistics(1, 2);
						}
					}
					else if (Grid4.lines_info(Tri_Index_, 2) == 3 || Grid4.lines_info(Tri_Index_, 2) == 4) // Inner Target or Outer Target
					{
						IfFlightOut_ = 7;
						boundary_start_ = 0;
						IfColl_ = 0;
						NeutralFluxStatistics(3, 1);

						InterscePoint[0][0] = 0;
						InterscePoint[0][1] = secx;
						InterscePoint[0][2] = secy;
						InterscePoint[0][3] = resolveTargetIndex(
							Tri_Index_, Grid4.lines_info(Tri_Index_, 2),
							secx, secy, XY_[1]);
						InterscePoint[0][4] = 1;
						InterscePoint[0][5] = 2;
						Zone_ = 7;
						return;
					}

					if (Track_test)
					{
						std::cout << "New index: " << Tri_Index_ << endl;
					}
					if (Zone_ < 6)
					{
						XY_[0] = Tri_B2_[Tri_Index_][0];
						XY_[1] = Tri_B2_[Tri_Index_][1];
					}
					else
					{
						XY_[0] = -1;
						XY_[1] = -1;
					}
					return;
				}
			}
		}
		else
		{
			if (Track_test)
				std::cout << "3weicengchuqu?" << endl;
		}
	}

	if (!FindIt)
	{
		if (!Grid4.Ifingrid(Tri_Index_, X_new_[0], X_new_[1]))
		{
			int fallback_edge = -1;
			double fallback_x = 0.0;
			double fallback_y = 0.0;
			double fallback_fraction = 0.0;
			if (nearestTriangleEdgeCrossing(Tri_Index_, X_[0], X_[1], X_new_[0], X_new_[1],
											fallback_edge, fallback_x, fallback_y, fallback_fraction))
			{
				X_new_[0] = fallback_x;
				X_new_[1] = fallback_y;
				dt_trace_ = dt_ * fallback_fraction;
				d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
				if (K_flight == 1 && Rand_flight_ > d_flight_)
				{
					IfColl_ = 1;
					boundary_start_ = 0;
					const double previous_d_flight = d_flight_ / exp(-dt_trace_ / dt_);
					if (log(Rand_flight_ / previous_d_flight) < -1)
					{
						std::cout << "error fallback in Caltrace_Tri()" << endl;
						pause();
					}
					dt_trace_ = -dt_ * log(Rand_flight_ / previous_d_flight);
					for (int i = 0; i < 3; i++)
						X_new_[i] = X_[i] + V_[i] * dt_trace_;
					NumParStat();
					return;
				}

				IfColl_ = 0;
				boundary_start_ = 0;
				NumParStat();
				const int line_info = Grid4.lines_info(Tri_Index_, fallback_edge);
				const int neighbor = Grid4.tris_[Tri_Index_].neigh[fallback_edge * 3];
				if (line_info == 0)
				{
					Tri_Index_ = neighbor;
					nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
					NeutralFluxStatistics(5, 1);
				}
				else if (line_info == -1 || line_info == -2)
				{
					EnterAdditionalCell(line_info);
					return;
				}
				else if (line_info == 1)
				{
					NeutralFluxStatistics(4, 1);
					IfFlightOut_ = 1;
					InterscePoint[0][0] = 0;
					InterscePoint[0][1] = fallback_x;
					InterscePoint[0][2] = fallback_y;
					InterscePoint[0][3] = XY_[0] >= 0 ? XY_[0] - 24 : 0;
					InterscePoint[0][4] = 18;
					InterscePoint[0][5] = fallback_edge;
					XY_[0] = -1;
					XY_[1] = -1;
					Tri_Index_ = -1;
					Zone_ = 1;
					return;
				}
				else if (line_info == 2)
				{
					Tri_Index_ = neighbor;
					nudgePointInsideTriangle(Tri_Index_, X_[0], X_[1]);
					if (Zone_ < 6)
					{
						Zone_ = 6;
						NeutralFluxStatistics(1, 1);
					}
					else
					{
						Zone_ = 5;
						NeutralFluxStatistics(1, 2);
					}
				}
				else if (line_info == 3 || line_info == 4)
				{
					IfFlightOut_ = 7;
					NeutralFluxStatistics(3, 1);
					InterscePoint[0][0] = 0;
					InterscePoint[0][1] = fallback_x;
					InterscePoint[0][2] = fallback_y;
					InterscePoint[0][3] = resolveTargetIndex(
						Tri_Index_, line_info, fallback_x, fallback_y, XY_[1]);
					InterscePoint[0][4] = 1;
					InterscePoint[0][5] = fallback_edge;
					Zone_ = 7;
					return;
				}

				if (Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_ && Zone_ < 6)
				{
					XY_[0] = Tri_B2_[Tri_Index_][0];
					XY_[1] = Tri_B2_[Tri_Index_][1];
				}
				else
				{
					XY_[0] = -1;
					XY_[1] = -1;
				}
				return;
			}
			if (!Grid4.Ifingrid(Tri_Index_, X_new_[0], X_new_[1]))
			{
				if (K_D2Flight && isHydrogenMoleculeIon())
				{
					RecordCxFate(
						HighEnergyCxFate::NumericalLoss);
					IfColl_ = 0;
					boundary_start_ = 0;
					IfFlightOut_ = 7;
					Zone_ = 7;
					Weight_ = 0.;
					return;
				}
				std::cerr << "Caltrace_Tri lost particle: name=" << name_
						  << " charge=" << Charge_
						  << " zone=" << Zone_
						  << " tri=" << Tri_Index_
						  << " x=" << X_[0] << "," << X_[1]
						  << " x_new=" << X_new_[0] << "," << X_new_[1]
						  << std::endl;
				RecordCxFate(HighEnergyCxFate::NumericalLoss);
				++caltrace_lost_loss_events_;
				caltrace_lost_loss_weight_ += diagnosticEventWeight();
				IfColl_ = 0;
				boundary_start_ = 0;
				IfFlightOut_ = 7;
				Zone_ = 7;
				Weight_ = 0.;
				return;
			}
		}
		IfColl_ = 1;
		boundary_start_ = 0;
		dt_trace_ = dt_;
		d_flight_ = d_flight_ * exp(-dt_trace_ / dt_);
		if (K_flight == 1)
		{ // Rand_flight_ > d_flight_
			if (Rand_flight_ > d_flight_)
			{
				if (Track_test)
				{
					std::cout << "tiaoshi5: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
					std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
				}
				IfColl_ = 1;
				boundary_start_ = 0;
				/*if (this == &D2)
					std::cout << "dt_trace5: " << dt_trace_ << " ";*/
				if (log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_))) < -1)
				{
					std::cout << "error 4 in Caltrace_Tri()" << endl;
					pause();
				}
				dt_trace_ = -dt_ * log(Rand_flight_ / (d_flight_ / exp(-dt_trace_ / dt_)));
				for (int i = 0; i < 3; i++)
				{
					X_new_[i] = X_[i] + V_[i] * dt_trace_;
				}
				NumParStat();
				return;
			}
			else
			{
				if (Track_test)
				{
					std::cout << "tiaoshi9: " << name_ << "\t" << Tri_Index_ << "\t" << X_[0] << ", " << X_[1] << "\t" << X_[2] << "\t";
					std::cout << X_new_[0] << ", " << X_new_[1] << "\t" << X_new_[2] << endl;
				}
				// std::cout << "no collision: " << Rand_flight_ << " " << d_flight_ << endl;
				IfColl_ = 0;
				NumParStat();
			}
		}
	}
}

double Particle::collisionStatWeight() const
{
	return Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now);
}

double Particle::diagnosticEventWeight() const
{
	return Weight_ * (defer_flight_stats_ ? deferred_flight_stat_scale_ : NumPar_now);
}

void Particle::recordSourceLaunch()
{
	if (Charge_ < 0 || Charge_ > MaxCharge_)
		return;
	const std::size_t stratum = static_cast<std::size_t>(source_stratum_);
	if (stratum >= static_cast<std::size_t>(SourceStratum::Count))
		return;
	const double represented_weight =
		Weight_ * (defer_flight_stats_ ? deferred_flight_stat_scale_ : NumPar_now);
	launchedWeightByStratum_[Charge_][stratum] += represented_weight;
	launchedEventsByStratum_[Charge_][stratum] += 1;
}

void Particle::recordTargetLaunch(int target, double position_fraction)
{
	if (target < 0 || target >= static_cast<int>(targetLaunchAudit_.size()))
		return;
	TargetLaunchAudit &audit = targetLaunchAudit_[target];
	const double represented_weight = diagnosticEventWeight();
	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	const double energy_eV =
		mass_ > 0. ? 0.5 * mass_ * speed * speed / qe : 0.;
	const auto tangent = Grid4.InwardTargetTangent(target);
	const double inward_cosine = speed > 0.
		? (V_[0] * -tangent.second + V_[1] * tangent.first) / speed
		: 0.;

	++audit.events;
	audit.represented_weight += represented_weight;
	audit.position_fraction_weighted += represented_weight * position_fraction;
	audit.energy_weighted += represented_weight * energy_eV;
	audit.speed_weighted += represented_weight * speed;
	audit.inward_cosine_weighted += represented_weight * inward_cosine;
	if (!K_BenchmarkCore &&
		(OutputMode == "diagnostic" || OutputMode == "legacy_full"))
	{
		if (this == &D)
			D_TargetLaunchSpectrum.record(target, energy_eV, inward_cosine, represented_weight);
		else if (this == &D2)
			D2_TargetLaunchSpectrum.record(target, energy_eV, inward_cosine, represented_weight);
	}

	const int expected_triangle = Grid4.targetIndex(target, 0);
	if (Tri_Index_ != expected_triangle ||
		!Grid4.Ifingrid(expected_triangle, X_[0], X_[1]))
		++audit.invalid_position_events;
	if (!(inward_cosine > 0.))
		++audit.outward_velocity_events;

	int b2_i = -1;
	int b2_j = -1;
	if (expected_triangle >= 0 &&
		static_cast<std::size_t>(expected_triangle) < Grid4.tris_.size() &&
		Grid4.if_in_plasmagrid(expected_triangle) == 1)
	{
		b2_i = Grid4.b2_index(expected_triangle, 0);
		b2_j = Grid4.b2_index(expected_triangle, 1);
	}
	if (XY_[0] != b2_i || XY_[1] != b2_j)
		++audit.b2_mismatch_events;
}

void Particle::WriteTargetLaunchAudit(const string &path) const
{
	std::ofstream out(path);
	if (!out)
		throw std::runtime_error("Cannot write target launch diagnostics: " + path);
	out << std::setprecision(17);
	out << "target,side,radial_index,triangle,triangle_edge,b2_i,b2_j,"
		   "r0,z0,r1,z1,inward_normal_r,inward_normal_z,events,"
		   "represented_weight_s-1,mean_position_fraction,mean_energy_eV,"
		   "mean_speed_m_s,mean_inward_cosine,invalid_position_events,"
		   "outward_velocity_events,b2_mismatch_events\n";
	for (int target = 0; target < static_cast<int>(targetLaunchAudit_.size()); ++target)
	{
		const TargetLaunchAudit &audit = targetLaunchAudit_[target];
		const double inverse_weight =
			audit.represented_weight > 0. ? 1. / audit.represented_weight : 0.;
		const int triangle = Grid4.targetIndex(target, 0);
		int b2_i = -1;
		int b2_j = -1;
		if (triangle >= 0 &&
			static_cast<std::size_t>(triangle) < Grid4.tris_.size() &&
			Grid4.if_in_plasmagrid(triangle) == 1)
		{
			b2_i = Grid4.b2_index(triangle, 0);
			b2_j = Grid4.b2_index(triangle, 1);
		}
		const auto tangent = Grid4.InwardTargetTangent(target);
		out << target << ','
			<< TargetSideName(target) << ','
			<< TargetLocalIndex(static_cast<int>(target)) << ','
			<< triangle << ',' << Grid4.targetIndex(target, 1) << ','
			<< b2_i << ',' << b2_j << ','
			<< Grid4.Target(target, 0) << ',' << Grid4.Target(target, 1) << ','
			<< Grid4.Target(target, 2) << ',' << Grid4.Target(target, 3) << ','
			<< -tangent.second << ',' << tangent.first << ','
			<< audit.events << ',' << audit.represented_weight << ','
			<< audit.position_fraction_weighted * inverse_weight << ','
			<< audit.energy_weighted * inverse_weight << ','
			<< audit.speed_weighted * inverse_weight << ','
			<< audit.inward_cosine_weighted * inverse_weight << ','
			<< audit.invalid_position_events << ','
			<< audit.outward_velocity_events << ','
			<< audit.b2_mismatch_events << '\n';
	}
	out.close();
	if (!out)
		throw std::runtime_error("Failed writing target launch diagnostics: " + path);
}

void Particle::recordSurfaceReemission(int surface_type, int surface_index,
									  double tangent_cos, double tangent_sin)
{
	std::vector<SurfaceReemissionAudit> *audits = nullptr;
	std::vector<SurfaceReemissionAudit> *source_audits = nullptr;
	std::array<double, 4> segment{};
	if (surface_type == 11 && surface_index >= 0 &&
		surface_index < Grid4.Wall_.Wall_num())
	{
		audits = &wallReemissionAudit_;
		source_audits = &wallReemissionByPrimarySourceAudit_;
		segment = Grid4.Wall_.Segment(surface_index);
	}
	else if (surface_type == 1 && surface_index >= 0 &&
			 surface_index < TargetCount())
	{
		audits = &targetReemissionAudit_;
		source_audits = &targetReemissionByPrimarySourceAudit_;
		segment = {
			Grid4.Target(surface_index, 0), Grid4.Target(surface_index, 1),
			Grid4.Target(surface_index, 2), Grid4.Target(surface_index, 3)};
	}
	else
	{
		return;
	}
	if (surface_index >= static_cast<int>(audits->size()))
		audits->resize(static_cast<std::size_t>(surface_index + 1));
	SurfaceReemissionAudit &audit = (*audits)[surface_index];
	const std::size_t source_count =
		static_cast<std::size_t>(SourceStratum::Count);
	const std::size_t primary_source =
		static_cast<std::size_t>(primary_source_stratum_);
	const std::size_t required_source_size =
		(static_cast<std::size_t>(surface_index) + 1) * source_count;
	if (source_audits->size() < required_source_size)
		source_audits->resize(required_source_size);
	const double represented_weight = diagnosticEventWeight();
	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	const double energy_eV =
		mass_ > 0. ? 0.5 * mass_ * speed * speed / qe : 0.;
	const double inward_cosine = speed > 0.
		? (V_[0] * -tangent_sin + V_[1] * tangent_cos) / speed
		: 0.;
	const double dx = segment[2] - segment[0];
	const double dy = segment[3] - segment[1];
	const double length2 = dx * dx + dy * dy;
	double position_fraction = 0.;
	double surface_distance = std::numeric_limits<double>::infinity();
	if (length2 > 0.)
	{
		position_fraction =
			((X_[0] - segment[0]) * dx + (X_[1] - segment[1]) * dy) /
			length2;
		const double projection_x = segment[0] + position_fraction * dx;
		const double projection_y = segment[1] + position_fraction * dy;
		surface_distance = std::hypot(X_[0] - projection_x, X_[1] - projection_y);
	}

	const double position_tolerance = 1.e-8;
	const double distance_tolerance =
		1.e-8 * (1. + std::sqrt(std::max(0., length2)));
	const bool invalid_surface_position =
		!std::isfinite(surface_distance) ||
		position_fraction < -position_tolerance ||
		position_fraction > 1. + position_tolerance ||
		surface_distance > distance_tolerance;
	const bool outside_current_triangle =
		Tri_Index_ < 0 ||
		static_cast<std::size_t>(Tri_Index_) >= Grid4.tris_.size() ||
		!Grid4.Ifingrid(Tri_Index_, X_[0], X_[1]);
	const bool outward_velocity = !(inward_cosine > 0.);
	auto update_audit = [&](SurfaceReemissionAudit &entry)
	{
		++entry.events;
		entry.represented_weight += represented_weight;
		entry.position_fraction_weighted +=
			represented_weight * position_fraction;
		entry.energy_weighted += represented_weight * energy_eV;
		entry.speed_weighted += represented_weight * speed;
		entry.inward_cosine_weighted += represented_weight * inward_cosine;
		entry.maximum_surface_distance =
			std::max(entry.maximum_surface_distance, surface_distance);
		if (invalid_surface_position)
			++entry.invalid_surface_position_events;
		if (outside_current_triangle)
			++entry.outside_current_triangle_events;
		if (outward_velocity)
			++entry.outward_velocity_events;
	};
	update_audit(audit);
	if (primary_source < source_count)
		update_audit((*source_audits)[
			static_cast<std::size_t>(surface_index) * source_count + primary_source]);
}

void Particle::WriteSurfaceReemissionAudit(const string &path) const
{
	WriteSurfaceReemissionAuditImpl(path, false);
}

void Particle::RecordCutPlaneCrossing(bool additional_cell)
{
	if (!std::isfinite(CutPlaneZ))
		return;
	const double z0 = X_old_[1] - CutPlaneZ, z1 = X_[1] - CutPlaneZ;
	if (!(z0 * z1 < 0.))
		return;
	const double r = X_old_[0] + (X_[0] - X_old_[0]) * z0 / (z0 - z1);
	const int column = (r < CutPlaneRSplit ? 0 : 2) + (z1 > 0. ? 0 : 1);
	const double weight = diagnosticEventWeight();
	cutPlaneFlux_[static_cast<std::size_t>(primary_source_stratum_)][column] += weight;
	const int bin = static_cast<int>(std::floor((r - 1.30) / 0.02));
	if (bin >= 0 && bin < static_cast<int>(cutPlaneR_.size()))
	{
		cutPlaneR_[bin][z1 > 0. ? 0 : 1] += weight;
		if (primary_source_stratum_ == SourceStratum::IT || primary_source_stratum_ == SourceStratum::OT)
			cutPlaneRTarget_[bin][z1 > 0. ? 0 : 1] += weight;
		if (additional_cell)
			cutPlaneRAdditional_[bin][z1 > 0. ? 0 : 1] += weight;
	}
}

void Particle::WriteCutPlaneFluxAudit(const string &path) const
{
	if (!std::isfinite(CutPlaneZ))
		return;
	std::ofstream out(path);
	out << std::setprecision(10)
		<< "cut_z_m,r_split_m,primary_source_stratum,hfs_up_s-1,hfs_down_s-1,lfs_up_s-1,lfs_down_s-1\n";
	for (std::size_t s = 0; s < cutPlaneFlux_.size(); ++s)
		out << CutPlaneZ << ',' << CutPlaneRSplit << ','
			<< sourceStratumName(static_cast<SourceStratum>(s)) << ','
			<< cutPlaneFlux_[s][0] << ',' << cutPlaneFlux_[s][1] << ','
			<< cutPlaneFlux_[s][2] << ',' << cutPlaneFlux_[s][3] << '\n';
	std::ofstream hist(path.substr(0, path.size() - 4) + "_by_R.csv");
	hist << std::setprecision(10) << "r_low_m,r_high_m,up_s-1,down_s-1,target_born_up_s-1,target_born_down_s-1,additional_cell_up_s-1,additional_cell_down_s-1\n";
	for (std::size_t b = 0; b < cutPlaneR_.size(); ++b)
		hist << 1.30 + 0.02 * b << ',' << 1.32 + 0.02 * b << ',' << cutPlaneR_[b][0] << ','
			 << cutPlaneR_[b][1] << ',' << cutPlaneRTarget_[b][0] << ',' << cutPlaneRTarget_[b][1] << ','
			 << cutPlaneRAdditional_[b][0] << ',' << cutPlaneRAdditional_[b][1] << '\n';
}

void Particle::WriteSurfaceReemissionByPrimarySourceAudit(
	const string &path) const
{
	WriteSurfaceReemissionAuditImpl(path, true);
}

bool Particle::RecordWallSideImpact(int wall, int hit_path)
{
	if (wall < 0 || wall >= Grid4.Wall_.Wall_num())
		return true;
	if (wallSideImpactAudit_.size() <
		static_cast<std::size_t>(Grid4.Wall_.Wall_num()))
		wallSideImpactAudit_.resize(
			static_cast<std::size_t>(Grid4.Wall_.Wall_num()));

	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	// EIRENE's two-point additional surface has outward normal
	// (A1,A2)=(sin,-cos) for the wall ordering used by Grid4.
	const double outward_velocity =
		V_[0] * Grid4.Wall_.Sin_Wall(wall) -
		V_[1] * Grid4.Wall_.Cos_Wall(wall);
	const double outward_cosine = speed > 0. ? outward_velocity / speed : 0.;
	const bool reflecting_side = outward_velocity >= 0.;
	const int side = reflecting_side ? 0 : 1;
	WallSideImpactAudit &audit = wallSideImpactAudit_[wall];
	const double represented_weight = diagnosticEventWeight();
	++audit.events[side];
	audit.represented_weight[side] += represented_weight;
	audit.energy_weighted[side] += represented_weight * 1.5 * Tn_;
	audit.outward_cosine_weighted[side] +=
		represented_weight * outward_cosine;
	if (hit_path >= 0 && hit_path < 2)
	{
		++audit.events_by_path[side][hit_path];
		audit.represented_weight_by_path[side][hit_path] += represented_weight;
	}
	return reflecting_side;
}

void Particle::ContinueThroughBacksideWall()
{
	IfColl_ = 0;
	IfFlightOut_ = 0;
	boundary_start_ = 0;
	if (in_additional_cell_ || InterscePoint[0][5] < 0.)
	{
		in_additional_cell_ = true;
		Tri_Index_ = -1;
		XY_[0] = -1;
		XY_[1] = -1;
		Zone_ = 6;
		return;
	}
	if (Tri_Index_ >= 0 &&
		static_cast<std::size_t>(Tri_Index_) < Grid4.tris_.size())
	{
		synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
		return;
	}
	const int tri = findTriangleAlongRay(X_[0], X_[1], V_);
	if (tri >= 0)
	{
		Tri_Index_ = tri;
		synchronizeMesh3LocationFromTriangle(Tri_Index_, XY_, Zone_);
		return;
	}
	Weight_ = 0.;
	Zone_ = 7;
}

void Particle::WriteWallSideImpactAudit(const string &path) const
{
	std::ofstream out(path);
	if (!out)
		throw std::runtime_error("Cannot write wall-side impact audit: " + path);
	out << "species,wall,r0,z0,r1,z1,side,events,incident_flux_s-1,"
		   "mean_kinetic_energy_eV,mean_outward_cosine,tri_interior_events,"
		   "tri_interior_flux_s-1,additional_cell_events,"
		   "additional_cell_flux_s-1,action\n";
	out << std::scientific << std::setprecision(12);
	for (int wall = 0; wall < Grid4.Wall_.Wall_num(); ++wall)
	{
		const WallSideImpactAudit empty{};
		const WallSideImpactAudit &audit =
			wall < static_cast<int>(wallSideImpactAudit_.size())
				? wallSideImpactAudit_[wall]
				: empty;
		const auto &segment = Grid4.Wall_.Segment(wall);
		for (int side = 0; side < 2; ++side)
		{
			const double inverse_weight = audit.represented_weight[side] > 0.
				? 1. / audit.represented_weight[side]
				: 0.;
			out << name_ << ',' << wall << ','
				<< segment[0] << ',' << segment[1] << ','
				<< segment[2] << ',' << segment[3] << ','
				<< (side == 0 ? "reflecting" : "back") << ','
				<< audit.events[side] << ','
				<< audit.represented_weight[side] << ','
				<< audit.energy_weighted[side] * inverse_weight << ','
				<< audit.outward_cosine_weighted[side] * inverse_weight << ','
				<< audit.events_by_path[side][0] << ','
				<< audit.represented_weight_by_path[side][0] << ','
				<< audit.events_by_path[side][1] << ','
				<< audit.represented_weight_by_path[side][1] << ','
				<< (side == 0 || K_EireneWallSide == 0
						? "surface_model"
						: K_EireneWallSide == 1 ? "absorbed" : "transparent")
				<< '\n';
		}
	}
}

void Particle::WriteSurfaceReemissionAuditImpl(
	const string &path, bool by_primary_source) const
{
	std::ofstream out(path);
	out << "surface_type,surface_index,";
	if (by_primary_source)
		out << "primary_source_stratum,";
	out << "side,radial_index,r0,z0,r1,z1,"
		   "inward_normal_r,inward_normal_z,events,represented_weight_s-1,"
		   "mean_position_fraction,max_surface_distance_m,mean_energy_eV,"
		   "mean_speed_m_s,mean_inward_cosine,invalid_surface_position_events,"
		   "outside_current_triangle_events,outward_velocity_events\n";
	auto write_rows = [&out](const char *surface_type,
							 const std::vector<SurfaceReemissionAudit> &audits,
							 const std::vector<SurfaceReemissionAudit> &source_audits,
							 int count, bool target, bool by_primary_source)
	{
		const std::size_t source_count =
			static_cast<std::size_t>(SourceStratum::Count);
		for (int index = 0; index < count; ++index)
		{
			std::array<double, 4> segment{};
			double tangent_cos = 0.;
			double tangent_sin = 0.;
			if (target)
			{
				segment = {
					Grid4.Target(index, 0), Grid4.Target(index, 1),
					Grid4.Target(index, 2), Grid4.Target(index, 3)};
				const auto tangent = Grid4.InwardTargetTangent(index);
				tangent_cos = tangent.first;
				tangent_sin = tangent.second;
			}
			else
			{
				segment = Grid4.Wall_.Segment(index);
				tangent_cos = Grid4.Wall_.Cos_Wall(index);
				tangent_sin = Grid4.Wall_.Sin_Wall(index);
			}
			const std::size_t rows = by_primary_source ? source_count : 1;
			for (std::size_t source = 0; source < rows; ++source)
			{
				const SurfaceReemissionAudit empty{};
				const std::size_t source_index =
					static_cast<std::size_t>(index) * source_count + source;
				const SurfaceReemissionAudit &audit = by_primary_source
					? (source_index < source_audits.size()
						   ? source_audits[source_index]
						   : empty)
					: (index < static_cast<int>(audits.size())
						   ? audits[index]
						   : empty);
				const double inverse_weight = audit.represented_weight > 0.
					? 1. / audit.represented_weight
					: 0.;
				out << surface_type << ',' << index << ',';
				if (by_primary_source)
					out << sourceStratumName(
						static_cast<SourceStratum>(source)) << ',';
				out << (target ? TargetSideName(index) : "Wall") << ','
					<< (target ? TargetLocalIndex(static_cast<int>(index)) : -1) << ','
					<< segment[0] << ',' << segment[1] << ','
					<< segment[2] << ',' << segment[3] << ','
					<< -tangent_sin << ',' << tangent_cos << ','
					<< audit.events << ',' << audit.represented_weight << ','
					<< audit.position_fraction_weighted * inverse_weight << ','
					<< audit.maximum_surface_distance << ','
					<< audit.energy_weighted * inverse_weight << ','
					<< audit.speed_weighted * inverse_weight << ','
					<< audit.inward_cosine_weighted * inverse_weight << ','
					<< audit.invalid_surface_position_events << ','
					<< audit.outside_current_triangle_events << ','
					<< audit.outward_velocity_events << '\n';
			}
		}
	};
	write_rows("Wall", wallReemissionAudit_,
			   wallReemissionByPrimarySourceAudit_, Grid4.Wall_.Wall_num(),
			   false, by_primary_source);
	write_rows("Target", targetReemissionAudit_,
			   targetReemissionByPrimarySourceAudit_, TargetCount(),
			   true, by_primary_source);
}

void Particle::ApplyRussianRoulette()
{
	if (!K_Roulette || Weight_ <= 0.)
		return;
	if (W_RouletteMin <= 0. || W_RouletteTarget <= W_RouletteMin)
		return;
	if (Zone_ <= 1)
		return;
	if (MeshMode == 1 && Zone_ >= 6)
		return;
	if (MeshMode == 3 && Zone_ >= 7)
		return;
	if (Weight_ >= W_RouletteMin)
		return;

	const double survival_probability = Weight_ / W_RouletteTarget;
	++RouletteTrials;
	if (Tools::Random() < survival_probability)
	{
		Weight_ = W_RouletteTarget;
		++RouletteSurvived;
	}
	else
	{
		Weight_ = 0.;
		++RouletteKilled;
	}
}

Particle::State Particle::SaveState() const
{
	State state{};
	state.owner = const_cast<Particle *>(this);
	state.Tri_Index = Tri_Index_;
	state.Charge = Charge_;
	state.ChargeTag = ChargeTag_;
	state.Zone = Zone_;
	state.GridIndex = GridIndex_;
	state.boundary_start = boundary_start_;
	state.IfColl = IfColl_;
	state.IfFlightOut = IfFlightOut_;
	state.Zone_old = Zone_old_;
	state.GridIndex_old = GridIndex_old_;
	state.dt = dt_;
	state.dt_trace = dt_trace_;
	state.Tn = Tn_;
	state.Weight = Weight_;
	state.splitDepth = split_depth_;
	state.importanceRegion = importance_region_;
	state.wwImportance = ww_importance_;
	state.wwRegion = ww_region_;
	state.sourceStratum = source_stratum_;
	state.primarySourceStratum = primary_source_stratum_;
	state.primarySpecies = primary_species_;
	state.primaryHistoryId = primary_history_id_;
	state.hasLastCx = has_last_cx_;
	state.lastCxPending = last_cx_pending_;
	state.lastCxSource = last_cx_source_;
	state.lastCxTriangle = last_cx_triangle_;
	state.lastCxB2I = last_cx_b2_i_;
	state.lastCxB2J = last_cx_b2_j_;
	state.lastCxR = last_cx_r_;
	state.lastCxZ = last_cx_z_;
	state.lastCxEnergyBeforeEV = last_cx_energy_before_eV_;
	state.lastCxEnergyAfterEV = last_cx_energy_after_eV_;
	state.lastCxLocalNiM3 = last_cx_local_ni_m3_;
	state.lastCxLocalTiEV = last_cx_local_Ti_eV_;
	state.lastCxPitchBin = last_cx_pitch_bin_;
	state.lastCxPoloidalAngleBin = last_cx_poloidal_angle_bin_;
	state.lastCxPoloidalFractionBin =
		last_cx_poloidal_fraction_bin_;
	state.pathLengthFromLastCxM = path_length_from_last_cx_m_;
	state.ionizationOpticalDepthFromLastCx =
		ionization_optical_depth_from_last_cx_;
	state.neutralNeutralCollisionsSinceLastCx =
		neutral_neutral_collisions_since_last_cx_;
	state.neutralDCollisionsSinceLastCx =
		neutral_D_collisions_since_last_cx_;
	state.neutralD2CollisionsSinceLastCx =
		neutral_D2_collisions_since_last_cx_;
	state.neutralNeutralEnergyChangeSinceLastCxEV =
		neutral_neutral_energy_change_since_last_cx_eV_;
	state.neutralNeutralAbsEnergyChangeSinceLastCxEV =
		neutral_neutral_abs_energy_change_since_last_cx_eV_;
	state.cxCount = cx_count_;
	state.atomCxCount = atom_cx_count_;
	state.cxFatePending = cx_fate_pending_;
	state.highEnergyCxFatePending = high_energy_cx_fate_pending_;
	state.subsequentCxTransitionPending =
		subsequent_cx_transition_pending_;
	state.subsequentCxPreviousBirthTriangle =
		subsequent_cx_previous_birth_triangle_;
	state.subsequentCxPreviousBirthEnergyBin =
		subsequent_cx_previous_birth_energy_bin_;
	state.subsequentCxPreviousSource = subsequent_cx_previous_source_;
	state.subsequentCxFateTriangle = subsequent_cx_fate_triangle_;
	state.subsequentCxPreEnergyEV = subsequent_cx_pre_energy_eV_;
	for (int i = 0; i < 3; ++i)
		state.subsequentCxPreVelocity[i] =
			subsequent_cx_pre_velocity_[i];
	state.subsequentCxRepresentedWeight =
		subsequent_cx_represented_weight_;
	state.chargedIntermediateSinceLastCx =
		charged_intermediate_since_last_cx_;
	state.D2pOriginChannel = D2p_origin_channel_;
	state.targetReemissionGeneration = target_reemission_generation_;
	state.lastReflectionSurfaceType = last_reflection_surface_type_;
	state.lastReflectionSurfaceIndex = last_reflection_surface_index_;
	state.reflectionGeneration = reflection_generation_;
	state.reflectionGenerationAtLastCx =
		reflection_generation_at_last_cx_;
	state.lambda_now = lambda_now_;
	state.d_flight = d_flight_;
	state.Rand_flight = Rand_flight_;
	state.distanceSinceTargetEmission = distance_since_target_emission_;
	state.timeSinceTargetEmission = time_since_target_emission_;
	state.D2p_current_flight_steps = D2p_current_flight_steps_;
	state.D2p_current_created_by_cx = D2p_current_created_by_cx_;
	state.inAdditionalCell = in_additional_cell_;
	state.additionalCellExitTag = additional_cell_exit_tag_;
	state.V = V_;
	for (int i = 0; i < 3; ++i)
	{
		state.X[i] = X_[i];
		state.X_new[i] = X_new_[i];
		state.X_old[i] = X_old_[i];
		state.Xold[i] = Xold_[i];
		state.XY[i] = XY_[i];
	}
	for (int i = 0; i < 8; ++i)
		state.V_Charge[i] = V_Charge_[i];
	for (int i = 0; i < 2; ++i)
	{
		state.fate[i] = fate_[i];
		state.sourcePar[i] = sourcePar_[i];
		state.sourceGrid[i] = sourceGrid_[i];
	}
	for (int i = 0; i < 4; ++i)
		state.sourceWall[i] = sourceWall_[i];
	for (int i = 0; i < 10; ++i)
		for (int j = 0; j < 6; ++j)
			state.intersection[i][j] = InterscePoint[i][j];
	return state;
}

void Particle::RestoreState(const State &state)
{
	Tri_Index_ = state.Tri_Index;
	Charge_ = state.Charge;
	ChargeTag_ = state.ChargeTag;
	Zone_ = state.Zone;
	GridIndex_ = state.GridIndex;
	boundary_start_ = state.boundary_start;
	IfColl_ = state.IfColl;
	IfFlightOut_ = state.IfFlightOut;
	Zone_old_ = state.Zone_old;
	GridIndex_old_ = state.GridIndex_old;
	dt_ = state.dt;
	dt_trace_ = state.dt_trace;
	Tn_ = state.Tn;
	Weight_ = state.Weight;
	split_depth_ = state.splitDepth;
	importance_region_ = state.importanceRegion;
	ww_importance_ = state.wwImportance;
	ww_region_ = state.wwRegion;
	source_stratum_ = state.sourceStratum;
	primary_source_stratum_ = state.primarySourceStratum;
	primary_species_ = state.primarySpecies;
	primary_history_id_ = state.primaryHistoryId;
	has_last_cx_ = state.hasLastCx;
	last_cx_pending_ = state.lastCxPending;
	last_cx_source_ = state.lastCxSource;
	last_cx_triangle_ = state.lastCxTriangle;
	last_cx_b2_i_ = state.lastCxB2I;
	last_cx_b2_j_ = state.lastCxB2J;
	last_cx_r_ = state.lastCxR;
	last_cx_z_ = state.lastCxZ;
	last_cx_energy_before_eV_ = state.lastCxEnergyBeforeEV;
	last_cx_energy_after_eV_ = state.lastCxEnergyAfterEV;
	last_cx_local_ni_m3_ = state.lastCxLocalNiM3;
	last_cx_local_Ti_eV_ = state.lastCxLocalTiEV;
	last_cx_pitch_bin_ = state.lastCxPitchBin;
	last_cx_poloidal_angle_bin_ = state.lastCxPoloidalAngleBin;
	last_cx_poloidal_fraction_bin_ =
		state.lastCxPoloidalFractionBin;
	path_length_from_last_cx_m_ = state.pathLengthFromLastCxM;
	ionization_optical_depth_from_last_cx_ =
		state.ionizationOpticalDepthFromLastCx;
	neutral_neutral_collisions_since_last_cx_ =
		state.neutralNeutralCollisionsSinceLastCx;
	neutral_D_collisions_since_last_cx_ =
		state.neutralDCollisionsSinceLastCx;
	neutral_D2_collisions_since_last_cx_ =
		state.neutralD2CollisionsSinceLastCx;
	neutral_neutral_energy_change_since_last_cx_eV_ =
		state.neutralNeutralEnergyChangeSinceLastCxEV;
	neutral_neutral_abs_energy_change_since_last_cx_eV_ =
		state.neutralNeutralAbsEnergyChangeSinceLastCxEV;
	cx_count_ = state.cxCount;
	atom_cx_count_ = state.atomCxCount;
	cx_fate_pending_ = state.cxFatePending;
	high_energy_cx_fate_pending_ = state.highEnergyCxFatePending;
	subsequent_cx_transition_pending_ =
		state.subsequentCxTransitionPending;
	subsequent_cx_previous_birth_triangle_ =
		state.subsequentCxPreviousBirthTriangle;
	subsequent_cx_previous_birth_energy_bin_ =
		state.subsequentCxPreviousBirthEnergyBin;
	subsequent_cx_previous_source_ =
		state.subsequentCxPreviousSource;
	subsequent_cx_fate_triangle_ = state.subsequentCxFateTriangle;
	subsequent_cx_pre_energy_eV_ = state.subsequentCxPreEnergyEV;
	for (int i = 0; i < 3; ++i)
		subsequent_cx_pre_velocity_[i] =
			state.subsequentCxPreVelocity[i];
	subsequent_cx_represented_weight_ =
		state.subsequentCxRepresentedWeight;
	charged_intermediate_since_last_cx_ =
		state.chargedIntermediateSinceLastCx;
	D2p_origin_channel_ = state.D2pOriginChannel;
	target_reemission_generation_ = state.targetReemissionGeneration;
	last_reflection_surface_type_ = state.lastReflectionSurfaceType;
	last_reflection_surface_index_ = state.lastReflectionSurfaceIndex;
	reflection_generation_ = state.reflectionGeneration;
	reflection_generation_at_last_cx_ =
		state.reflectionGenerationAtLastCx;
	lambda_now_ = state.lambda_now;
	d_flight_ = state.d_flight;
	Rand_flight_ = state.Rand_flight;
	distance_since_target_emission_ = state.distanceSinceTargetEmission;
	time_since_target_emission_ = state.timeSinceTargetEmission;
	D2p_current_flight_steps_ = state.D2p_current_flight_steps;
	D2p_current_created_by_cx_ = state.D2p_current_created_by_cx;
	in_additional_cell_ = state.inAdditionalCell;
	additional_cell_exit_tag_ = state.additionalCellExitTag;
	V_ = state.V;
	for (int i = 0; i < 3; ++i)
	{
		X_[i] = state.X[i];
		X_new_[i] = state.X_new[i];
		X_old_[i] = state.X_old[i];
		Xold_[i] = state.Xold[i];
		XY_[i] = state.XY[i];
	}
	for (int i = 0; i < 8; ++i)
		V_Charge_[i] = state.V_Charge[i];
	for (int i = 0; i < 2; ++i)
	{
		fate_[i] = state.fate[i];
		sourcePar_[i] = state.sourcePar[i];
		sourceGrid_[i] = state.sourceGrid[i];
	}
	for (int i = 0; i < 4; ++i)
		sourceWall_[i] = state.sourceWall[i];
	for (int i = 0; i < 10; ++i)
		for (int j = 0; j < 6; ++j)
			InterscePoint[i][j] = state.intersection[i][j];
}

int Particle::PhysicalImportanceRegion() const
{
	if (XY_[0] < 0 || XY_[0] >= N_poloidal ||
		XY_[1] < 0 || XY_[1] >= N_radial)
		return 0;
	if (XY_[0] < ImportanceMainPoloidalBegin ||
		XY_[0] > ImportanceMainPoloidalEnd)
		return 1;
	return 2;
}

void Particle::ApplyRegionalImportance(std::queue<State> &pending_states)
{
	const int new_region = PhysicalImportanceRegion();
	if (importance_region_ < 0)
	{
		importance_region_ = new_region;
		return;
	}
	if (!K_Splitting || Weight_ <= 0. || new_region == importance_region_)
		return;
	if (new_region == 0 || importance_region_ == 0)
	{
		importance_region_ = new_region;
		return;
	}

	const double old_importance = RegionImportance[importance_region_];
	const double new_importance = RegionImportance[new_region];
	importance_region_ = new_region;
	if (old_importance <= 0.0 || new_importance <= 0.0)
		return;

	const double ratio = new_importance / old_importance;
	if (ratio > 1.0)
	{
		if (MaxSplit < 2)
			return;
		int split_count = static_cast<int>(std::floor(ratio));
		const double fraction = ratio - split_count;
		if (Tools::Random() < fraction)
			++split_count;
		split_count = std::max(1, std::min(split_count, MaxSplit));
		const int max_children_by_min_weight =
			W_SplitMin > 0.0
				? static_cast<int>(std::floor(Weight_ / W_SplitMin))
				: split_count;
		split_count = std::min(split_count, max_children_by_min_weight);
		if (split_count < 2)
		{
			++SplitSuppressedByMinWeight;
			return;
		}

		Weight_ /= split_count;
		++split_depth_;
		State child = SaveState();
		for (int i = 1; i < split_count; ++i)
			pending_states.push(child);
		++SplitEvents;
		SplitChildrenCreated += static_cast<unsigned long long>(split_count - 1);
		SplitMaxPendingStates =
			std::max(SplitMaxPendingStates,
					 static_cast<unsigned long long>(pending_states.size()));
		return;
	}

	if (ratio < 1.0)
	{
		++ImportanceRouletteTrials;
		if (Tools::Random() < ratio)
		{
			Weight_ /= ratio;
			++ImportanceRouletteSurvived;
		}
		else
		{
			Weight_ = 0.0;
			++ImportanceRouletteKilled;
		}
	}
}

// Weight window by region and atom energy (K_WeightWindow 1), applied at the start of every flight.
// Importance: 1 in the main chamber, WWDivertorImportance in the divertor legs; D/H/T atoms at or
// above WWHighEnergyEV are multiplied by WWHighEnergyImportance. Outside the B2 mesh the last
// B2-mapped region is kept. Going up in importance splits the particle into children of equal
// weight (same history, so history-level statistics stay valid); going down plays roulette with
// survival probability I_new/I_old and restores the expected weight. Both are unbiased.
void Particle::ApplyWeightWindow(std::queue<State> &pending_states)
{
	if (!K_WeightWindow || Weight_ <= 0. || Charge_ != 0)
		return;
	int region = PhysicalImportanceRegion();
	if (region == 0)
		region = ww_region_ > 0 ? ww_region_ : 2;
	ww_region_ = region;
	double importance = region == 1 ? WWDivertorImportance : 1.0;
	if ((this == &D || this == &H || this == &T) && mass_ > 0.)
	{
		const double energy_eV = 0.5 * mass_ *
			(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
		if (energy_eV >= WWHighEnergyEV)
			importance *= WWHighEnergyImportance;
	}
	if (!(importance > 0.))
		return;
	if (!(ww_importance_ > 0.))
	{
		ww_importance_ = importance;
		return;
	}
	const double ratio = importance / ww_importance_;
	ww_importance_ = importance;
	if (ratio > 1.0 + 1e-12)
	{
		int split_count = static_cast<int>(std::floor(ratio));
		if (Tools::Random() < ratio - split_count)
			++split_count;
		split_count = std::min(split_count, std::max(1, MaxSplit));
		// children must stay above the transport cut-off weight of Push_Tri (1e-3)
		const int by_weight = static_cast<int>(std::floor(Weight_ / 2.e-3));
		split_count = std::min(split_count, by_weight);
		if (split_count < 2)
		{
			++SplitSuppressedByMinWeight;
			return;
		}
		Weight_ /= split_count;
		++split_depth_;
		State child = SaveState();
		for (int i = 1; i < split_count; ++i)
			pending_states.push(child);
		++SplitEvents;
		SplitChildrenCreated += static_cast<unsigned long long>(split_count - 1);
		SplitMaxPendingStates = std::max(
			SplitMaxPendingStates,
			static_cast<unsigned long long>(pending_states.size()));
	}
	else if (ratio < 1.0 - 1e-12)
	{
		++ImportanceRouletteTrials;
		if (Tools::Random() < ratio)
		{
			Weight_ /= ratio;
			++ImportanceRouletteSurvived;
		}
		else
		{
			// pending first-fate records die with the particle: their expected weight is carried
			// by the survivors, so nothing is scored as unresolved
			cx_fate_pending_ = false;
			high_energy_cx_fate_pending_ = false;
			subsequent_cx_transition_pending_ = false;
			Weight_ = 0.0;
			++ImportanceRouletteKilled;
		}
	}
}

void Particle::beginDeferredCollisionStats(double scale)
{
	auto beginVector = [scale](std::vector<ParCollCar> &cars)
	{
		for (auto &car : cars)
			car.BeginDeferredStats(scale);
	};
	beginVector(Ion_);
	beginVector(Rec_);
	beginVector(CX_);
	beginVector(CX_DT_);
	beginVector(Ela_);
	beginVector(Ela_DT_);
	beginVector(MAR_);
	beginVector(Diss1_);
	beginVector(Diss2_);
	beginVector(Diss3_);
	beginVector(R_with_H_);
	beginVector(R_with_H2_);
	for (auto &row : DS_)
		beginVector(row);
}

void Particle::endDeferredCollisionStats()
{
	auto endVector = [](std::vector<ParCollCar> &cars)
	{
		for (auto &car : cars)
			car.EndDeferredStats();
	};
	endVector(Ion_);
	endVector(Rec_);
	endVector(CX_);
	endVector(CX_DT_);
	endVector(Ela_);
	endVector(Ela_DT_);
	endVector(MAR_);
	endVector(Diss1_);
	endVector(Diss2_);
	endVector(Diss3_);
	endVector(R_with_H_);
	endVector(R_with_H2_);
	for (auto &row : DS_)
		endVector(row);
}

void Particle::BeginDeferredFlightStats(double scale)
{
	beginDeferredCollisionStats(scale);
	defer_flight_stats_ = true;
	deferred_flight_stat_scale_ = scale;
	const std::size_t chargeStates = MaxCharge_ + 1;
	pendingGridN_.assign(static_cast<std::size_t>(gridCellCount()) * chargeStates, 0.0);
	pendingGridE_.assign(pendingGridN_.size(), 0.0);
	pendingGridV_.assign(static_cast<std::size_t>(gridCellCount()) * 3 * chargeStates, 0.0);
	pendingTriN_.assign(static_cast<std::size_t>(num_trimesh_) * chargeStates, 0.0);
	pendingTriE_.assign(pendingTriN_.size(), 0.0);
	pendingTriV_.assign(static_cast<std::size_t>(num_trimesh_) * 3 * chargeStates, 0.0);
	pendingCxIonBefore_.assign(static_cast<std::size_t>(gridCellCount()) * 3 * chargeStates, 0.0);
	pendingCxIonAfter_.assign(pendingCxIonBefore_.size(), 0.0);
	pendingCxNeutralBefore_.assign(pendingCxIonBefore_.size(), 0.0);
	pendingCxNeutralAfter_.assign(pendingCxIonBefore_.size(), 0.0);
	pendingB2TrackLengthByStratum_.assign(chargeStates, {});
	pendingB2EnergyByStratum_.assign(chargeStates, {});
	pendingB2TrackLengthByCellAndStratum_.assign(
		b2TrackLengthByCellAndStratum_.size(), 0.0);
	pendingTriTrackLengthByStratum_.assign(chargeStates, {});
	pendingTriEnergyByStratum_.assign(chargeStates, {});
}

void Particle::EndDeferredFlightStats()
{
	if (!defer_flight_stats_)
		return;
	endDeferredCollisionStats();
	for (int i = 0; i < N_poloidal; ++i)
		for (int j = 0; j < N_radial; ++j)
			for (int c = 0; c <= MaxCharge_; ++c)
			{
				const std::size_t scalar = gridScalarIndex(i, j, c);
				Sum_n_[i][j][c] += pendingGridN_[scalar] * deferred_flight_stat_scale_;
				Sum_E_[i][j][c] += pendingGridE_[scalar] * deferred_flight_stat_scale_;
				for (int m = 0; m < 3; ++m)
				{
					const std::size_t vector = gridVectorIndex(i, j, m, c);
					Sum_V_[i][j][m][c] += pendingGridV_[vector] * deferred_flight_stat_scale_;
					Sum_V_CX_Ion_Be_[i][j][m][c] += pendingCxIonBefore_[vector] * deferred_flight_stat_scale_;
					Sum_V_CX_Ion_Af_[i][j][m][c] += pendingCxIonAfter_[vector] * deferred_flight_stat_scale_;
					Sum_V_CX_Neu_Be_[i][j][m][c] += pendingCxNeutralBefore_[vector] * deferred_flight_stat_scale_;
					Sum_V_CX_Neu_Af_[i][j][m][c] += pendingCxNeutralAfter_[vector] * deferred_flight_stat_scale_;
				}
			}
	for (int t = 0; t < num_trimesh_; ++t)
		for (int c = 0; c <= MaxCharge_; ++c)
		{
			const std::size_t scalar = triScalarIndex(t, c);
			Tri_Sum_n_[t][c] += pendingTriN_[scalar] * deferred_flight_stat_scale_;
			Tri_Sum_E_[t][c] += pendingTriE_[scalar] * deferred_flight_stat_scale_;
			for (int m = 0; m < 3; ++m)
				Tri_Sum_V_[t][m][c] += pendingTriV_[triVectorIndex(t, m, c)] * deferred_flight_stat_scale_;
		}
	for (int c = 0; c <= MaxCharge_; ++c)
		for (std::size_t source = 0;
			 source < static_cast<std::size_t>(SourceStratum::Count); ++source)
		{
			b2TrackLengthByStratum_[c][source] +=
				pendingB2TrackLengthByStratum_[c][source] * deferred_flight_stat_scale_;
			b2EnergyByStratum_[c][source] +=
				pendingB2EnergyByStratum_[c][source] * deferred_flight_stat_scale_;
		}
	for (std::size_t index = 0; index < b2TrackLengthByCellAndStratum_.size(); ++index)
		b2TrackLengthByCellAndStratum_[index] +=
			pendingB2TrackLengthByCellAndStratum_[index] * deferred_flight_stat_scale_;
	for (int c = 0; c <= MaxCharge_; ++c)
		for (std::size_t source = 0;
			 source < static_cast<std::size_t>(SourceStratum::Count); ++source)
		{
			triTrackLengthByStratum_[c][source] +=
				pendingTriTrackLengthByStratum_[c][source] * deferred_flight_stat_scale_;
			triEnergyByStratum_[c][source] +=
				pendingTriEnergyByStratum_[c][source] * deferred_flight_stat_scale_;
		}
	defer_flight_stats_ = false;
	deferred_flight_stat_scale_ = 1.0;
	pendingGridN_.clear();
	pendingGridE_.clear();
	pendingGridV_.clear();
	pendingTriN_.clear();
	pendingTriE_.clear();
	pendingTriV_.clear();
	pendingCxIonBefore_.clear();
	pendingCxIonAfter_.clear();
	pendingCxNeutralBefore_.clear();
	pendingCxNeutralAfter_.clear();
	pendingB2EnergyByStratum_.clear();
	pendingB2TrackLengthByCellAndStratum_.clear();
	pendingTriEnergyByStratum_.clear();
}

void Particle::addDensityStatGrid(int i, int j, int charge, double n)
{
	if (defer_flight_stats_)
	{
		pendingGridN_[gridScalarIndex(i, j, charge)] += n;
		return;
	}
	Sum_n_[i][j][charge] += n;
}

void Particle::addFlightStatGrid(int i, int j, int charge, double n, double energy, const std::vector<double> &v)
{
	const std::size_t source = static_cast<std::size_t>(primary_source_stratum_);
	if (charge >= 0 && charge <= MaxCharge_ &&
		source < static_cast<std::size_t>(SourceStratum::Count))
	{
		auto &track_length = defer_flight_stats_
			? pendingB2TrackLengthByStratum_
			: b2TrackLengthByStratum_;
		auto &source_energy = defer_flight_stats_
			? pendingB2EnergyByStratum_
			: b2EnergyByStratum_;
		track_length[charge][source] += n;
		source_energy[charge][source] += energy;
		const std::size_t source_count =
			static_cast<std::size_t>(SourceStratum::Count);
		const std::size_t index =
			gridScalarIndex(i, j, charge) * source_count + source;
		auto &spatial_track_length = defer_flight_stats_
			? pendingB2TrackLengthByCellAndStratum_
			: b2TrackLengthByCellAndStratum_;
		spatial_track_length[index] += n;
	}
	if (defer_flight_stats_)
	{
		const std::size_t scalar = gridScalarIndex(i, j, charge);
		pendingGridN_[scalar] += n;
		pendingGridE_[scalar] += energy;
		for (int m = 0; m < 3; ++m)
			pendingGridV_[gridVectorIndex(i, j, m, charge)] += v[m] * n;
		return;
	}
	Sum_n_[i][j][charge] += n;
	Sum_E_[i][j][charge] += energy;
	for (int m = 0; m < 3; ++m)
		Sum_V_[i][j][m][charge] += v[m] * n;
}

void Particle::addFlightStatTri(int tri, int charge, double n, double energy, const std::vector<double> &v)
{
	const std::size_t source = static_cast<std::size_t>(primary_source_stratum_);
	if (charge >= 0 && charge <= MaxCharge_ &&
		source < static_cast<std::size_t>(SourceStratum::Count))
	{
		auto &track_length = defer_flight_stats_
			? pendingTriTrackLengthByStratum_
			: triTrackLengthByStratum_;
		auto &source_energy = defer_flight_stats_
			? pendingTriEnergyByStratum_
			: triEnergyByStratum_;
		track_length[charge][source] += n;
		source_energy[charge][source] += energy;
	}
	if (defer_flight_stats_)
	{
		const std::size_t scalar = triScalarIndex(tri, charge);
		pendingTriN_[scalar] += n;
		pendingTriE_[scalar] += energy;
		for (int m = 0; m < 3; ++m)
			pendingTriV_[triVectorIndex(tri, m, charge)] += v[m] * n;
		return;
	}
	Tri_Sum_n_[tri][charge] += n;
	Tri_Sum_E_[tri][charge] += energy;
	for (int m = 0; m < 3; ++m)
		Tri_Sum_V_[tri][m][charge] += v[m] * n;
}

void Particle::addCxVelocityBeforeGrid(int i, int j, int component, int charge, double ion, double neutral, double n)
{
	if (K_BenchmarkCore)
		return;
	if (defer_flight_stats_)
	{
		const std::size_t vector = gridVectorIndex(i, j, component, charge);
		pendingCxIonBefore_[vector] += ion * n;
		pendingCxNeutralBefore_[vector] += neutral * n;
		return;
	}
	Sum_V_CX_Ion_Be_[i][j][component][charge] += ion * n;
	Sum_V_CX_Neu_Be_[i][j][component][charge] += neutral * n;
}

void Particle::addCxVelocityAfterGrid(int i, int j, int component, int charge, double ion, double neutral, double n)
{
	if (K_BenchmarkCore)
		return;
	if (defer_flight_stats_)
	{
		const std::size_t vector = gridVectorIndex(i, j, component, charge);
		pendingCxIonAfter_[vector] += ion * n;
		pendingCxNeutralAfter_[vector] += neutral * n;
		return;
	}
	Sum_V_CX_Ion_Af_[i][j][component][charge] += ion * n;
	Sum_V_CX_Neu_Af_[i][j][component][charge] += neutral * n;
}

namespace MolecularCard
{
	// Electron-impact reactions of D2 and D2+ as given in the SOLPS-ITER input.dat (block 4b / 4c) and
	// applied by EIRENE (XSTEI, FPATHM, UPDMOL): EELEC is the electron energy per event [eV], EHEAVY =
	// ESCD1 + ESCD2 the kinetic energy released to the heavy products [eV]. The parent's kinetic energy
	// E0 is shared among the products by mass (EATDS / EPLDS(., 1)), EHEAVY by inverse mass (., 2).
	constexpr double IonEElec = -15.4;                          // H.4 2.2.9   e + D2  -> D2+ + 2e
	constexpr double Diss1EElec = -10.5, Diss1EHeavy = 6.0;     // H.4 2.2.5g  e + D2  -> 2 D + e
	constexpr double Diss2EElec = -25.0, Diss2EHeavy = 10.0;    // H.4 2.2.10  e + D2  -> D + D+ + 2e
	constexpr double DS1EElec = -15.5, DS1EHeavy = 0.5;         // H.4 2.2.11  e + D2+ -> 2 D+ + 2e
	constexpr double DS2EElec = -10.4, DS2EHeavy = 8.6;         // H.4 2.2.12  e + D2+ -> D + D+ + e
	// H.4 2.2.14  e + D2+ -> 2 D: ISCDE 30300, i.e. EHEAVY = -EELEC = <sigma v E>_H.8 / <sigma v>_H.4
	// (the "16" / "18" on that card is the number of the H.8 reaction, not an energy)
}

void Particle::scorePlasmaSource(ParCollCar &channel, double momentum, double ion_energy, double electron_energy)
{
	const double w = collisionStatWeight();
	channel.Mu_Add(XY_, momentum * w);
	channel.E_Add(XY_, ion_energy * w);
	channel.E_n_Add(XY_, electron_energy * w);
	if (MeshMode == 3 && Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_)
	{
		channel.Mu_Add(Tri_Index_, momentum * w);
		channel.E_Add(Tri_Index_, ion_energy * w);
		channel.E_n_Add(Tri_Index_, electron_energy * w);
	}
}

double Particle::drHeavyEnergyEV(double dr_rate) const
{
	const int i = XY_[0], j = XY_[1];
	if (!(dr_rate > 0.) || i < 0 || j < 0 || i >= N_poloidal || j >= N_radial)
		return 0.;
	const double value = ne[i][j] * R2_2_14_H8.calH8(Te[i][j] * EireneElectronTemperatureScale) / dr_rate;
	return std::isfinite(value) && value > 0. ? value : 0.;
}

std::vector<std::pair<const char *, ParCollCar *>> Particle::trackLengthChannels()
{
	std::vector<std::pair<const char *, ParCollCar *>> channels;
	auto add = [&channels](const char *name, std::vector<ParCollCar> &channel)
	{
		if (!channel.empty())
			channels.push_back({name, &channel[0]});
	};
	// the same channels whose cs_now() make up lambda_now_ in CalLambda (MeshMode 3)
	add("Ion", Ion_);
	add("CX", CX_);
	add("CXDT", CX_DT_);
	add("R_with_H", R_with_H_);
	add("R_with_H2", R_with_H2_);
	if (this == &H2 || this == &D2 || this == &T2)
	{
		add("Diss1", Diss1_);
		add("Diss2", Diss2_);
		add("Ela", Ela_);
		add("ElaDT", Ela_DT_);
	}
	return channels;
}

/// @brief track-length estimator of every reaction rate along the current segment
void Particle::trackLengthCollisionStats()
{
	// cs_now() is refreshed for every flight step only with K_Tn == 1 (CalLambda)
	if (!K_TrackLengthSources || MeshMode != 3 || K_Tn != 1 || Charge_ != 0 || in_additional_cell_)
		return;
	if (!std::isfinite(dt_trace_) || !(dt_trace_ > 0.) ||
		Tri_Index_ < 0 || Tri_Index_ >= num_trimesh_ || Zone_ >= 6)
		return;
	if (!track_length_channels_ready_)
	{
		for (auto &channel : trackLengthChannels())
			track_length_channels_.push_back(channel.second);
		track_length_channels_ready_ = true;
	}
	const double weight_time = collisionStatWeight() * dt_trace_;
	for (ParCollCar *channel : track_length_channels_)
		channel->TL_Add(Tri_Index_, XY_, weight_time);

	// Parallel momentum and energy sources: the expectation of what the MeshMode 3
	// collision estimator scores per event. The CX partner ion is drawn from the
	// drifting Maxwellian (SampleIonVelocity): <v_i> = ua b, <v_i^2> = 3 e Ti / m + ua^2
	// (Tools::Maxwell: -ln r ~ Gamma(3/2) with mean 1). Not covered: elastic D2-D+ (the partner is
	// drawn sigma(g) g weighted and scattered), n-n collisions, sigma(g) g weighted D CX partners.
	const int i = XY_[0], j = XY_[1];
	if (i < 0 || j < 0 || i >= N_poloidal || j >= N_radial)
		return;
	const double v_par = B[i][j][0] * V_[0] + B[i][j][1] * V_[1] + B[i][j][2] * V_[2];
	const double v2 = V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2];
	const double ua = ua_D_1[i][j];
	const double ion_energy = 1.5 * Ti[i][j] * qe + 0.5 * Dmass * ua * ua; // <1/2 m v_i^2>
	if (this == &D)
	{
		if (K_mu == 2 || K_mu == 3)
			Ion_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, mass_ * v_par, 1.5 * Tn_ * qe);
		else if (K_mu == 1)
			Ion_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, mass_ * ua, 1.5 * Tn_ * qe + 0.5 * Dmass * ua * ua);
		if (DCxProductSampling == 0) // sigma(g) g weighted partners have no closed form
			CX_[0].TL_AddMuE(Tri_Index_, XY_, weight_time,
							 -Dmass * (ua - v_par), -(ion_energy - 0.5 * Dmass * v2));
	}
	else if (this == &D2)
	{
		// what the collision estimator scores per event (MolecularCard): the molecule's momentum
		// and E0 = 1/2 m v^2 go to the products by mass, EHEAVY by inverse mass
		const double atom_mass = 0.5 * mass_;
		const double e0 = 0.5 * mass_ * v2;
		Ion_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, 0., 0., MolecularCard::IonEElec * qe);
		Diss1_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, 0., 0., MolecularCard::Diss1EElec * qe);
		Diss2_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, atom_mass * v_par,
							0.5 * e0 + 0.5 * MolecularCard::Diss2EHeavy * qe, MolecularCard::Diss2EElec * qe);
		CX_[0].TL_AddMuE(Tri_Index_, XY_, weight_time, -Dmass * ua, -ion_energy);
		// D2+ from ionization and CX reacts at once (K_D2Flight 0, EIRENE NFOLI = -1) with the
		// molecule's velocity: branch k of 2.2.11 / 2.2.12 / 2.2.14 with probability DS_k / sum
		const double ds[3] = {DS_[1][0].cs_now(), DS_[1][1].cs_now(), DS_[1][2].cs_now()};
		const double ds_sum = ds[0] + ds[1] + ds[2];
		if (!K_D2Flight && ds_sum > 0.)
		{
			double formation = Ion_[0].cs_now() + CX_[0].cs_now();
			if (K_DT && K_CX_DT)
				formation += CX_DT_[0].cs_now();
			const double per_branch = weight_time * formation / ds_sum;
			DS_[1][0].TL_AddExpected(Tri_Index_, XY_, per_branch * ds[0], mass_ * v_par,
									 e0 + MolecularCard::DS1EHeavy * qe, MolecularCard::DS1EElec * qe, true);
			DS_[1][1].TL_AddExpected(Tri_Index_, XY_, per_branch * ds[1], atom_mass * v_par,
									 0.5 * e0 + 0.5 * MolecularCard::DS2EHeavy * qe, MolecularCard::DS2EElec * qe, true);
			DS_[1][2].TL_AddExpected(Tri_Index_, XY_, per_branch * ds[2], 0., 0.,
									 -drHeavyEnergyEV(ds[2]) * qe, true);
		}
	}
}

/// @brief per-cell and per-triangle reaction rates [events/s]: collision estimator
/// (SnColl_*) and track-length estimator (SnTL_*), written side by side for comparison, and the
/// plasma sources of each channel: parallel momentum (Smu, kg m s^-2), ion energy (SE, W) and
/// electron energy (SEe, W), per B2 cell and per triangle
void Particle::RecordCxCountAtIonization()
{
	const std::size_t bins = kCxCountBins + 1;
	const std::size_t strata = static_cast<std::size_t>(SourceStratum::Count);
	if (cx_count_ion_weight_.empty())
	{
		cx_count_ion_weight_.assign(strata * bins, 0.);
		cx_count_ion_events_.assign(strata * bins, 0);
	}
	const std::size_t stratum = static_cast<std::size_t>(primarySourceStratum());
	const std::size_t count = static_cast<std::size_t>(
		std::min<std::uint64_t>(atom_cx_count_, static_cast<std::uint64_t>(kCxCountBins)));
	cx_count_ion_weight_[stratum * bins + count] += diagnosticEventWeight();
	++cx_count_ion_events_[stratum * bins + count];
}

void Particle::DumpCxCountAtIonization() const
{
	std::ofstream out(Outputpath + "D_cx_count_at_ionization.csv");
	out << std::setprecision(12)
		<< "# atomic resonant CX events of a D atom between its creation (source launch or "
		   "molecular product; reflections keep the atom) and its volume ionization; "
		   "cx_count " << kCxCountBins << " collects all larger counts\n"
		<< "source,cx_count,weight_s-1,events\n";
	const std::size_t bins = kCxCountBins + 1;
	for (std::size_t k = 0; k < cx_count_ion_weight_.size(); ++k)
		if (cx_count_ion_events_[k])
			out << sourceStratumName(static_cast<SourceStratum>(k / bins)) << ',' << k % bins << ','
				<< cx_count_ion_weight_[k] << ',' << cx_count_ion_events_[k] << '\n';
}

void Particle::DumpTrackLengthSources()
{
	struct Channel
	{
		std::string name;
		ParCollCar *car;
		bool rate_tl;  // track-length reaction rate from TL_Add (else from TL_AddExpected)
		bool sources;  // momentum / energy sources have a track-length expectation
	};
	std::vector<Channel> channels;
	for (auto &channel : trackLengthChannels())
	{
		const std::string ch = channel.first;
		const bool sources = (this == &D && (ch == "Ion" || (ch == "CX" && DCxProductSampling == 0))) ||
							 (this == &D2 && (ch == "Ion" || ch == "Diss1" || ch == "Diss2" || ch == "CX"));
		channels.push_back({ch, channel.second, true, sources});
	}
	if (this == &D2 && !K_D2Flight && DS_.size() > 1)
		for (int k = 0; k < 3; ++k)
			channels.push_back({"DS" + std::to_string(k + 1), &DS_[1][k], false, true});
	auto write_cells = [this](const std::string &file, auto value)
	{
		std::ofstream out(Outputpath + file);
		out << std::setprecision(12);
		for (int i = 0; i < N_poloidal; ++i)
		{
			for (int j = 0; j < N_radial; ++j)
				out << value(i, j) << '\t';
			out << '\n';
		}
	};
	auto write_tris = [this](const std::string &file, auto value)
	{
		std::ofstream out(Outputpath + file);
		out << std::setprecision(12);
		for (int t = 0; t < num_trimesh_; ++t)
			out << value(t) << '\n';
	};
	for (const Channel &channel : channels)
	{
		ParCollCar *c = channel.car;
		const std::string tag = channel.name + "_" + name_ + "_0";
		write_cells("SnColl_" + tag, [c](int i, int j) { return c->Num_n_Coll(i, j); });
		write_cells("SnTL_" + tag, [c](int i, int j) { return c->Num_n_TL(i, j); });
		write_tris("SnTL_" + tag + "_Tri", [c](int t) { return c->Tri_Num_n_TL(t); });
		if (!channel.rate_tl)
			write_tris("SnColl_" + tag + "_Tri", [c](int t) { return c->Tri_Num_n_Coll(t); });
		if (!channel.sources)
			continue;
		write_tris("SmuColl_" + tag + "_Tri", [c](int t) { return c->Tri_Num_mu_Coll(t); });
		write_tris("SmuTL_" + tag + "_Tri", [c](int t) { return c->Tri_Num_mu_TL(t); });
		write_tris("SEColl_" + tag + "_Tri", [c](int t) { return c->Tri_Num_E_Coll(t); });
		write_tris("SETL_" + tag + "_Tri", [c](int t) { return c->Tri_Num_E_TL(t); });
		write_tris("SEeColl_" + tag + "_Tri", [c](int t) { return c->Tri_Num_Ee_Coll(t); });
		write_tris("SEeTL_" + tag + "_Tri", [c](int t) { return c->Tri_Num_Ee_TL(t); });
		write_cells("SmuColl_" + tag, [c](int i, int j) { return c->Num_mu_Coll(i, j); });
		write_cells("SmuTL_" + tag, [c](int i, int j) { return c->Num_mu_TL(i, j); });
		write_cells("SEColl_" + tag, [c](int i, int j) { return c->Num_E_Coll(i, j); });
		write_cells("SETL_" + tag, [c](int i, int j) { return c->Num_E_TL(i, j); });
		write_cells("SEeColl_" + tag, [c](int i, int j) { return c->Num_Ee_Coll(i, j); });
		write_cells("SEeTL_" + tag, [c](int i, int j) { return c->Num_Ee_TL(i, j); });
	}
	if (this == &D2)
	{
		// collision-estimator plasma sources of the channels without a track-length expectation
		for (auto &channel : trackLengthChannels())
		{
			const std::string ch = channel.first;
			if (ch != "Ela")
				continue;
			ParCollCar *c = channel.second;
			const std::string tag = ch + "_" + name_ + "_0";
			write_cells("SmuColl_" + tag, [c](int i, int j) { return c->Num_mu_Coll(i, j); });
			write_cells("SEColl_" + tag, [c](int i, int j) { return c->Num_E_Coll(i, j); });
		}
	}
}

void Particle::NumParStat()
{
	if (cx_flight_probe_)
	{
		const bool plasma = Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_ &&
			Grid4.if_in_plasmagrid(Tri_Index_) == 1;
		cx_flight_probe_->advance(CX_[0].cs_now(), Ion_[0].cs_now(), dt_trace_, plasma);
		for (int i = 0; i < 3; ++i)
		{
			X_old_[i] = X_[i];
			X_[i] = X_new_[i];
		}
		return;
	}
	trackLengthCollisionStats();
	const double segment_length = diagnosticSegmentLength(
		X_, X_new_, V_.data(), dt_trace_);
	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	if (TrackLengthAuditMode == 1 && MeshMode == 3 && Charge_ == 0 &&
		std::isfinite(dt_trace_) && dt_trace_ > 0. &&
		std::isfinite(speed) && speed > 0.)
	{
		int region = 2;
		if (Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_)
			region = Grid4.if_in_plasmagrid(Tri_Index_) == 1 ? 0 : 1;
		TrackLengthEstimatorAudit &audit = trackLengthEstimatorAudit_[region];
		const double represented_weight = Weight_ *
			(defer_flight_stats_ ? deferred_flight_stat_scale_ : NumPar_now);
		const double dx = X_new_[0] - X_[0];
		const double dy = X_new_[1] - X_[1];
		const double poloidal_displacement = std::sqrt(
			Tools::sqr(dx) + Tools::sqr(dy));
		const double poloidal_speed = std::sqrt(
			Tools::sqr(V_[0]) + Tools::sqr(V_[1]));
		++audit.segments;
		audit.represented_segment_weight += represented_weight;
		audit.primary_particle_seconds += represented_weight * dt_trace_;
		if (std::isfinite(poloidal_displacement) &&
			std::isfinite(poloidal_speed) && poloidal_speed > 0.)
		{
			const double geometric_time =
				poloidal_displacement / poloidal_speed;
			if (std::isfinite(geometric_time))
			{
				++audit.geometric_segments;
				audit.geometric_particle_seconds +=
					represented_weight * geometric_time;
				const double relative_difference =
					std::abs(geometric_time - dt_trace_) / dt_trace_;
				audit.maximum_relative_time_difference = std::max(
					audit.maximum_relative_time_difference,
					relative_difference);
				audit.weighted_absolute_time_difference +=
					std::abs(represented_weight) *
					std::abs(geometric_time - dt_trace_);
				if (relative_difference <= 1.e-8)
				{
					audit.closure_valid_primary_particle_seconds +=
						represented_weight * dt_trace_;
					audit.closure_valid_geometric_particle_seconds +=
						represented_weight * geometric_time;
				}
				else
				{
					++audit.kinematic_mismatch_segments;
					audit.mismatch_primary_particle_seconds +=
						represented_weight * dt_trace_;
				}
			}
		}
	}
	if (has_last_cx_ && std::isfinite(segment_length))
		path_length_from_last_cx_m_ += segment_length;
	if (!K_BenchmarkCore && has_last_cx_ && Charge_ == 0 &&
		std::isfinite(dt_trace_) && dt_trace_ > 0. &&
		!Ion_.empty())
	{
		double ionization_rate = 0.;
		if (MeshMode == 3 &&
			Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_)
			ionization_rate = Ion_[0].cs(Tri_Index_);
		else if (XY_[0] >= 0 && XY_[0] < N_poloidal &&
				 XY_[1] >= 0 && XY_[1] < N_radial)
			ionization_rate = Ion_[0].cs(XY_[0], XY_[1]);
		if (std::isfinite(ionization_rate) && ionization_rate > 0.)
			ionization_optical_depth_from_last_cx_ +=
				ionization_rate * dt_trace_;
	}
	X_old_[0] = X_[0];
	X_old_[1] = X_[1];
	X_old_[2] = X_[2];
	X_[0] = X_new_[0];
	X_[1] = X_new_[1];
	X_[2] = X_new_[2];
	RecordCutPlaneCrossing();
	const double kinetic_energy_eV = 0.5 * mass_ * speed * speed / qe;
	if (target_reemission_generation_ >= 0 && dt_trace_ > 0.)
	{
		distance_since_target_emission_ += speed * dt_trace_;
		time_since_target_emission_ += dt_trace_;
	}
	// std::cout << "dt_trace: " << dt_trace_ << endl;
	bool valid_b2_stat_cell =
		Zone_ < 6 && Zone_ > 1 &&
		IsRealCell(XY_[0], XY_[1]);
	if (MeshMode == 3 && Zone_ < 6 && Zone_ > 1)
	{
		valid_b2_stat_cell = false;
		if (Tri_Index_ >= 0 && Tri_Index_ < num_trimesh_ &&
			Grid4.if_in_plasmagrid(Tri_Index_) == 1)
		{
			const int b2_i = Grid4.b2_index(Tri_Index_, 0);
			const int b2_j = Grid4.b2_index(Tri_Index_, 1);
			if (IsRealCell(b2_i, b2_j))
			{
				XY_[0] = b2_i;
				XY_[1] = b2_j;
				valid_b2_stat_cell = true;
			}
		}
	}
	if (valid_b2_stat_cell)
	{
		if (Charge_ == 0)
		{
			if (K_flight == 1 || K_flight == 3)
			{
				const double n = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt_trace_;
				if (K_T_array == 1)
				{
					FT_.accumulateGrid(XY_[0], XY_[1], kinetic_energy_eV, V_[0], V_[1], V_[2], Weight_ * NumPar_now * dt_trace_);
				}
				addFlightStatGrid(XY_[0], XY_[1], Charge_, n, kinetic_energy_eV * n, V_);
			}
			else if (K_flight == 2)
			{
				const double n = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt;
				addFlightStatGrid(XY_[0], XY_[1], Charge_, n, kinetic_energy_eV * n, V_);
			}
		}

		if (Charge_ > 0)
		{
			Sum_V_[XY_[0]][XY_[1]][0][Charge_] += V_Charge_[3] * Weight_ * NumPar_now * dt;
			Sum_V_[XY_[0]][XY_[1]][1][Charge_] += V_Charge_[7] * Weight_ * NumPar_now * dt;
		}
	}
	if (MeshMode == 3)
	{
		// std::cout << "dt_trace: " << dt_trace_ << endl
		if (Charge_ == 0)
		{
			if (K_flight == 1 || K_flight == 3)
			{
				/*if (K_T_array == 1)
				{
					FT_.accumulateGrid(XY_[0], XY_[1], 1.5 * Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now * dt_trace_);
				}*/
				const double n = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt_trace_;
				addFlightStatTri(Tri_Index_, Charge_, n, kinetic_energy_eV * n, V_);
			}
			else if (K_flight == 2)
			{
				const double n = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt;
				addFlightStatTri(Tri_Index_, Charge_, n, kinetic_energy_eV * n, V_);
			}
		}

		if (Charge_ > 0)
		{
			Tri_Sum_V_[Tri_Index_][0][Charge_] += V_Charge_[3] * Weight_ * NumPar_now * dt;
			Tri_Sum_V_[Tri_Index_][1][Charge_] += V_Charge_[7] * Weight_ * NumPar_now * dt;
		}
	}
}

void Particle::CalProb()
{
	if (this == &H || this == &D || this == &T)
	{
		if (MeshMode == 3)
		{
			Ion_[0].SetTrics_cs(Tri_B2_);
			CX_[0].SetTrics_cs(Tri_B2_);
			if (K_CX_DT)
			{
				CX_DT_[0].SetTrics_cs(Tri_B2_);
			}
			for (int i = 0; i < num_trimesh_; i++)
			{
				Tri_Totalcs_[i][0] = Ion_[0].cs(i) + CX_[0].cs(i) + CX_DT_[0].cs(i) + R_with_H_[0].cs(i) + R_with_H2_[0].cs(i);
				Tri_CollProb_[i][0] = 1 - exp(-dt * Tri_Totalcs_[i][0]);
				Tri_lambda_[i][0] = 1 / Tri_Totalcs_[i][0];
			}
		}
		else
		{
			for (int i = RealCellBeginI(); i < RealCellEndI(); i++)
			{
				for (int j = RealCellBeginJ(); j < RealCellEndJ(); j++)
				{
					if (K_Prob == 1)
					{
						Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) + CX_DT_[0].cs(i, j);
						// std::cout << name_ + " cross: " << i << ", " << j << endl;
						// std::cout << Ion_[0].cs(i, j) << ", " << CX_[0].cs(i, j) << ", " << CX_DT_[0].cs(i, j) << endl;
						CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
						lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
						if (K_flight == 2)
						{
							if (i == 1 && j == 1)
							{
								lambda_min_[0] = lambda_[i][j][0];
							}
							else
							{
								lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
							}
						}
					}
					else if (K_Prob == 2)
					{
						CollProb_[i][j][0] = 1 - exp(-dt * Ion_[0].cs(i, j)) + 1 - exp(-dt * CX_[0].cs(i, j));
					}
					// CollProb_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j);
					//  std::cout << CollProb_[i][j][0] << '\t';
				}
				// std::cout << endl;
			}
			for (int i = 0; i < N_poloidal; i++)
			{
				for (int j = 0; j < N_radial; j++)
				{
					if (i == 0)
					{
						if (j == 0)
						{
							lambda_[i][j][0] = lambda_[i + 1][j + 1][0];
						}
						else if (j == N_radial - 1)
						{
							lambda_[i][j][0] = lambda_[i + 1][j - 1][0];
						}
						else
							lambda_[i][j][0] = lambda_[i + 1][j][0];
					}
					else
					{
						if (j == 0)
						{
							lambda_[i][j][0] = lambda_[i][j + 1][0];
						}
						if (j == N_radial - 1)
						{
							lambda_[i][j][0] = lambda_[i][j - 1][0];
						}
						if (i == N_poloidal - 1)
						{
							lambda_[i][j][0] = lambda_[i - 1][j][0];
						}
					}
				}
			}
		}
		CoreTotalcs_[0] = Ion_[0].Cor_cs() + CX_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
	}
	else if (this == &H2 || this == &D2 || this == &T2)
	{
		if (MeshMode == 3)
		{
			if (K_Prob == 1)
			{
				Ion_[0].SetTrics_cs(Tri_B2_);
				CX_[0].SetTrics_cs(Tri_B2_);
				Diss1_[0].SetTrics_cs(Tri_B2_);
				Diss2_[0].SetTrics_cs(Tri_B2_);
				Ela_[0].SetTrics_cs(Tri_B2_);

				DS_[1][0].SetTrics_cs(Tri_B2_);
				DS_[1][1].SetTrics_cs(Tri_B2_);
				DS_[1][2].SetTrics_cs(Tri_B2_);

				for (int i = 0; i < num_trimesh_; i++)
				{
					Tri_Totalcs_[i][0] = Ion_[0].cs(i) + CX_[0].cs(i) + Diss1_[0].cs(i) + Diss2_[0].cs(i) + Ela_[0].cs(i) + R_with_H_[0].cs(i) + R_with_H2_[0].cs(i);
					Tri_CollProb_[i][0] = 1 - exp(-dt * Tri_Totalcs_[i][0]);
					Tri_lambda_[i][0] = 1 / Tri_Totalcs_[i][0];

					Tri_Totalcs_[i][1] = DS_[1][0].cs(i) + DS_[1][1].cs(i) + DS_[1][2].cs(i);
					Tri_CollProb_[i][1] = 1 - exp(-dt * Tri_Totalcs_[i][1]);
					Tri_lambda_[i][1] = 1 / Tri_Totalcs_[i][1];
				}
			}
		}
		else if (MeshMode == 1)
		{
			for (int i = RealCellBeginI(); i < RealCellEndI(); i++)
			{
				for (int j = RealCellBeginJ(); j < RealCellEndJ(); j++)
				{
					if (K_Prob == 1)
					{
						Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) + Diss1_[0].cs(i, j) + Diss2_[0].cs(i, j) + Ela_[0].cs(i, j);
						CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
						lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
						Totalcs_[i][j][1] = DS_[1][0].cs(i, j) + DS_[1][1].cs(i, j) + DS_[1][2].cs(i, j);
						CollProb_[i][j][1] = 1 - exp(-dt * Totalcs_[i][j][1]);
						lambda_[i][j][1] = 1 / Totalcs_[i][j][1];
						if (i == 1 && j == 1)
						{
							lambda_min_[0] = lambda_[i][j][0];
						}
						else
						{
							lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
						}
					}
					else if (K_Prob == 2)
					{
						CollProb_[i][j][0] =
							1 - exp(-dt * Ion_[0].cs(i, j)) + 1 -
							exp(-dt * CX_[0].cs(i, j)) + 1 - exp(-dt * Diss1_[0].cs(i, j)) + 1 -
							exp(-dt * Diss2_[0].cs(i, j)) + 1 - exp(-dt * Ela_[0].cs(i, j));
						CollProb_[i][j][1] = 1 - exp(-dt * DS_[1][0].cs(i, j)) + 1 -
											 exp(-dt * DS_[1][1].cs(i, j)) + 1 -
											 exp(-dt * DS_[1][2].cs(i, j));
					}
				}
			}
			for (int i = 0; i < N_poloidal; i++)
			{
				for (int j = 0; j < N_radial; j++)
				{
					if (i == 0)
					{
						lambda_[i][j][0] = lambda_[i + 1][j][0];
						lambda_[i][j][1] = lambda_[i + 1][j][1];
						if (j == 0)
						{
							lambda_[i][j][0] = lambda_[i + 1][j + 1][0];
							lambda_[i][j][1] = lambda_[i + 1][j + 1][1];
						}
						if (j == N_radial - 1)
						{
							lambda_[i][j][0] = lambda_[i + 1][j - 1][0];
							lambda_[i][j][1] = lambda_[i + 1][j - 1][1];
						}
					}
					else
					{
						if (j == 0)
						{
							lambda_[i][j][0] = lambda_[i][j + 1][0];
							lambda_[i][j][1] = lambda_[i][j + 1][1];
						}
						if (j == N_radial - 1)
						{
							lambda_[i][j][0] = lambda_[i][j - 1][0];
							lambda_[i][j][1] = lambda_[i][j - 1][1];
						}
						if (i == N_poloidal - 1)
						{
							lambda_[i][j][0] = lambda_[i - 1][j][0];
							lambda_[i][j][1] = lambda_[i - 1][j][1];
						}
					}
				}
			}
		}
		CoreTotalcs_[0] = Ion_[0].Cor_cs() + CX_[0].Cor_cs() + Diss1_[0].Cor_cs() +
						  Diss2_[0].Cor_cs() + Ela_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
		CoreTotalcs_[1] = DS_[1][0].Cor_cs() + DS_[1][1].Cor_cs() + DS_[1][2].Cor_cs();
		CoreCollProb_[1] = 1 - exp(-dt * CoreTotalcs_[1]);
	}
	else if (this == &CD4)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) +
									Diss1_[0].cs(i, j) + Diss2_[0].cs(i, j);
				CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
				lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
				Totalcs_[i][j][1] = DS_[1][0].cs(i, j) + DS_[1][1].cs(i, j) +
									DS_[1][2].cs(i, j) + DS_[1][3].cs(i, j);
				CollProb_[i][j][1] = 1 - exp(-dt * Totalcs_[i][j][1]);
				lambda_[i][j][1] = 1 / Totalcs_[i][j][1];
				if (i == 1 && j == 1)
				{
					lambda_min_[0] = lambda_[i][j][0];
				}
				else
				{
					lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
				}
			}
		CoreTotalcs_[0] = Ion_[0].Cor_cs() + CX_[0].Cor_cs() + Diss1_[0].Cor_cs() + Diss2_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
		CoreTotalcs_[1] = DS_[1][0].Cor_cs() + DS_[1][1].Cor_cs() + DS_[1][2].Cor_cs() + DS_[1][3].Cor_cs();
		CoreCollProb_[1] = 1 - exp(-dt * CoreTotalcs_[1]);
	}
	else if (this == &CD3)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) +
									Diss1_[0].cs(i, j) + Diss2_[0].cs(i, j);
				CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
				lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
				Totalcs_[i][j][1] = DS_[1][0].cs(i, j) + DS_[1][1].cs(i, j) + DS_[1][2].cs(i, j);
				CollProb_[i][j][1] = 1 - exp(-dt * Totalcs_[i][j][1]);
				lambda_[i][j][1] = 1 / Totalcs_[i][j][1];
				if (i == 1 && j == 1)
				{
					lambda_min_[0] = lambda_[i][j][0];
				}
				else
				{
					lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
				}
			}
		CoreTotalcs_[0] =
			Ion_[0].Cor_cs() + CX_[0].Cor_cs() + Diss1_[0].Cor_cs() + Diss2_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
		CoreTotalcs_[1] = DS_[1][0].Cor_cs() + DS_[1][1].Cor_cs() + DS_[1][2].Cor_cs();
		CoreCollProb_[1] = 1 - exp(-dt * CoreTotalcs_[1]);
	}
	else if (this == &CD2)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) +
									Diss1_[0].cs(i, j) + Diss2_[0].cs(i, j);
				CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
				lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
				Totalcs_[i][j][1] = DS_[1][0].cs(i, j) + DS_[1][1].cs(i, j) + DS_[1][2].cs(i, j);
				CollProb_[i][j][1] = 1 - exp(-dt * Totalcs_[i][j][1]);
				lambda_[i][j][1] = 1 / Totalcs_[i][j][1];
				if (i == 1 && j == 1)
				{
					lambda_min_[0] = lambda_[i][j][0];
				}
				else
				{
					lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
				}
			}
		CoreTotalcs_[0] = Ion_[0].Cor_cs() + CX_[0].Cor_cs() + Diss1_[0].Cor_cs() + Diss2_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
		CoreTotalcs_[1] = DS_[1][0].Cor_cs() + DS_[1][1].Cor_cs() + DS_[1][2].Cor_cs();
		CoreCollProb_[1] = 1 - exp(-dt * CoreTotalcs_[1]);
	}
	else if (this == &CD1)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				Totalcs_[i][j][0] = Ion_[0].cs(i, j) + CX_[0].cs(i, j) +
									Diss1_[0].cs(i, j) + Diss2_[0].cs(i, j) + Diss3_[0].cs(i, j);
				CollProb_[i][j][0] = 1 - exp(-dt * Totalcs_[i][j][0]);
				lambda_[i][j][0] = 1 / Totalcs_[i][j][0];
				Totalcs_[i][j][1] = DS_[1][0].cs(i, j) + DS_[1][1].cs(i, j) + DS_[1][2].cs(i, j);
				CollProb_[i][j][1] = 1 - exp(-dt * Totalcs_[i][j][1]);
				lambda_[i][j][1] = 1 / Totalcs_[i][j][1];
				if (i == 1 && j == 1)
				{
					lambda_min_[0] = lambda_[i][j][0];
				}
				else
				{
					lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
				}
			}
		CoreTotalcs_[0] = Ion_[0].Cor_cs() + CX_[0].Cor_cs() + Diss1_[0].Cor_cs() + Diss2_[0].Cor_cs() + Diss3_[0].Cor_cs();
		CoreCollProb_[0] = 1 - exp(-dt * CoreTotalcs_[0]);
		CoreTotalcs_[1] = DS_[1][0].Cor_cs() + DS_[1][1].Cor_cs() + DS_[1][2].Cor_cs();
		CoreCollProb_[1] = 1 - exp(-dt * CoreTotalcs_[1]);
	}
	else if (this == &C)
	{
		for (int k = 0; k < MaxCharge_ + 1; k++)
		{
			for (int i = 0; i < N_poloidal; i++)
				for (int j = 0; j < N_radial; j++)
				{
					Totalcs_[i][j][k] = Ion_[k].cs(i, j) + CX_[k].cs(i, j) + Rec_[k].cs(i, j);
					CollProb_[i][j][k] = 1 - exp(-dt * Totalcs_[i][j][k]);
					lambda_[i][j][k] = 1 / Totalcs_[i][j][k];
					if (i == 1 && j == 1)
					{
						lambda_min_[0] = lambda_[i][j][0];
					}
					else
					{
						lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
					}
				}
			CoreTotalcs_[k] = Ion_[k].Cor_cs() + CX_[k].Cor_cs() + Rec_[k].Cor_cs();
			CoreCollProb_[k] = 1 - exp(-dt * CoreTotalcs_[k]);
		}
	}
	else if (this == &Ar)
	{
		for (int k = 0; k < MaxCharge_ + 1; k++)
		{
			for (int i = 0; i < N_poloidal; i++)
				for (int j = 0; j < N_radial; j++)
				{
					Totalcs_[i][j][k] = Ion_[k].cs(i, j) + CX_[k].cs(i, j) + Rec_[k].cs(i, j);
					CollProb_[i][j][k] = 1 - exp(-dt * Totalcs_[i][j][k]);
					lambda_[i][j][k] = 1 / Totalcs_[i][j][k];
					if (i == 1 && j == 1)
					{
						lambda_min_[0] = lambda_[i][j][0];
					}
					else
					{
						lambda_min_[0] = min(lambda_min_[0], lambda_[i][j][0]);
					}
				}
			CoreTotalcs_[k] = Ion_[k].Cor_cs() + CX_[k].Cor_cs() + Rec_[k].Cor_cs();
			CoreCollProb_[k] = 1 - exp(-dt * CoreTotalcs_[k]);
		}
	}
}

double Particle::CollProb()
{
	if (Zone_ == 1)
		return CoreCollProb_[Charge_];
	else if (Zone_ < 7)
		return CollProb_[XY_[0]][XY_[1]][Charge_];
	else
		throw std::logic_error("Invalid Zone_ in CollProb()");
}

void Particle::Coll()
{
	/*if (Zone_ > 5)
	{
		std::cout << "Particle shouldn't collde here!" << endl;
		exit(6);
	}*/
	/*if (X_[0] != X_new_[0])
	{
		std::cout << "collision error;" << endl;
		exit(0);
		pause();
	}*/

	collision_incoming_state_valid_ = true;
	collision_incoming_energy_eV_ =
		0.5 * mass_ * (Tools::sqr(V_[0]) + Tools::sqr(V_[1]) +
					   Tools::sqr(V_[2])) /
		qe;
	for (int component = 0; component < 3; ++component)
		collision_incoming_velocity_[component] = V_[component];

	double V_temp1 = 0.; // parallel velocity of D ion particle before collision
	double V_temp2;		 // parallel velocity of neutral particle before collision
	double V_temp3 = 0.; // parallel velocity of T ion particle before collision
	if (this == &H || this == &D || this == &T)
	{
		if (Charge_ == MaxCharge_)
		{
			Ion_factor = 0;
			CX_factor = 0;
			R_with_H_factor = 0;
			R_with_H2_factor = 0;
		}
		else
		{
			if (MeshMode == 1)
			{
				Ion_factor = Ion_[Charge_].cs(XY_, Zone_);
				if (K_Tn == 1)
				{
					CX_factor = CX_[Charge_].cs_now();
					if (K_CX_DT)
						CX_DT_factor = CX_DT_[Charge_].cs_now();
					else
						CX_DT_factor = 0.;
				}
				else if (K_Tn == 2)
				{
					CX_factor = CX_[Charge_].cs(XY_, Zone_);
					if (K_CX_DT)
						CX_DT_factor = CX_DT_[Charge_].cs(XY_, Zone_);
					else
						CX_DT_factor = 0.;
				}
			}
			else if (MeshMode == 3)
			{
				if (Zone_ < 6)
				{
					Ion_factor = Ion_[Charge_].cs(Tri_Index_);
					if (K_Tn == 1)
					{
						CX_factor = CX_[Charge_].cs_now();
						if (K_CX_DT)
							CX_DT_factor = CX_DT_[Charge_].cs_now();
						else
							CX_DT_factor = 0.;
					}
					else if (K_Tn == 2)
					{
						CX_factor = CX_[Charge_].cs(Tri_Index_);
						if (K_CX_DT)
							CX_DT_factor = CX_DT_[Charge_].cs(Tri_Index_);
						else
							CX_DT_factor = 0.;
					}
				}
				else
				{
					Ion_factor = 0;
					CX_factor = 0;
					CX_DT_factor = 0;
				}
				// Use the same n-n switch as CalLambda(), including cached rates.
				R_with_H_factor = K_NNCs ? R_with_H_[Charge_].cs(Tri_Index_) : 0.;
				R_with_H2_factor = K_NNCs ? R_with_H2_[Charge_].cs(Tri_Index_) : 0.;
			}
			// std::cout << Ion_factor << '\t' << CX_factor << '\t' << CX_DT_factor << '\t' << R_with_H_factor << '\t' << R_with_H2_factor << endl;
		}
		double rand_temp, Var_temp;
		if (K_flight == 1)
		{
			rand_temp = 0;
			Var_temp = 1;
		}
		else if (K_flight == 2)
		{
			rand_temp = Tools::Random();
			Var_temp = CollProb();
		}
		else if (K_flight == 3)
		{
			rand_temp = Tools::Random();
			if (K_Tn == 1)
			{
				Var_temp = lambda_min_[0] / lambda_now_;
			}
			else if (K_Tn == 2)
			{
				Var_temp = lambda_min_[0] / lambda_[XY_[0]][XY_[1]][0];
			}
			// std::cout << "CollProb: " << rand_temp << " " << Var_temp << endl;
		}
		double sigma_all;
		sigma_all = Ion_factor + CX_factor + CX_DT_factor + R_with_H_factor + R_with_H2_factor;
		// std::cout << rand_temp << '\t' << CollProb() << endl;
		if (rand_temp < Var_temp)
		{
			// std::cout << rand_temp << '\t' << CollProb() << endl;
			// std::cout << this->name() << '\t' << Tn_ << '\t';
			double rand_one = Tools::Random();
			if (rand_one < Ion_factor / sigma_all)
			{

				// std::cout << name_ << ": " << XY_[0] << ", " << XY_[1] << ", " << XY_[2] << endl;
				// std::cout << "X: " << ": " << X_[0] << ", " << X_[1] << ", " << X_[2] << endl;
				// std::cout << "1" << '\t';
				if (Zone_ > 5)
				{
					std::cout << "Collsion error 1 in Ion" << endl;
				}
				V_temp2 = B[XY_[0]][XY_[1]][0] * V_[0] + B[XY_[0]][XY_[1]][1] * V_[1] + B[XY_[0]][XY_[1]][2] * V_[2];

				if (MeshMode == 1)
				{
					Ion_[Charge_].n_Add(XY_, collisionStatWeight());
					if (K_mu == 2 || K_mu == 3)
					{
						Ion_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
						Ion_[Charge_].E_Add(XY_, 1.5 * Tn_ * qe * collisionStatWeight());
					}
					else if (K_mu == 1)
					{
						Ion_[Charge_].Mu_Add(XY_, mass_ * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
						Ion_[Charge_].E_Add(XY_, (1.5 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
					}
				}
				else if (MeshMode == 3)
				{
					Ion_[Charge_].n_Add(XY_, collisionStatWeight());
					if (K_mu == 2 || K_mu == 3)
					{
						Ion_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
						Ion_[Charge_].E_Add(XY_, 1.5 * Tn_ * qe * collisionStatWeight());
					}
					else if (K_mu == 1)
					{
						Ion_[Charge_].Mu_Add(XY_, mass_ * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
						Ion_[Charge_].E_Add(XY_, (1.5 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
					}

					Ion_[Charge_].n_Add(Tri_Index_, collisionStatWeight());
					if (K_mu == 2 || K_mu == 3)
					{
						Ion_[Charge_].Mu_Add(Tri_Index_, mass_ * V_temp2 * collisionStatWeight());
						Ion_[Charge_].E_Add(Tri_Index_, 1.5 * Tn_ * qe * collisionStatWeight());
					}
					else if (K_mu == 1)
					{
						Ion_[Charge_].Mu_Add(Tri_Index_, mass_ * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
						Ion_[Charge_].E_Add(Tri_Index_, (1.5 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
					}
				}

				if (K_D2Flight && this == &D && D2p_origin_channel_ >= 1 && D2p_origin_channel_ <= 2)
				{
					const int product_index = D2p_origin_channel_ - 1;
					++D2.D2p_secondary_D_ionized_events_[product_index];
					D2.D2p_secondary_D_ionized_weight_[product_index] += collisionStatWeight();
				}
				if (K_CxCountAtIonization && this == &D)
					RecordCxCountAtIonization();
				setfate(1, 5, Index_);
				Weight_ = 0;
				// std::cout << Weight_ << endl;
				return;
			}
			else if (rand_one < (Ion_factor + CX_factor) / sigma_all)
			{
				if (this == &H)
					SampleIonVelocity(1);
				else if (this == &D)
					SampleDCxIonVelocity(DCxProductSampling == 1);
				else
					SampleIonVelocity(3);
				CX_[Charge_].Set_V_relative(
					this == &H ? V_H_1_now[0] : (this == &D ? V_D_1_now[0] : V_T_1_now[0]),
					this == &H ? V_H_1_now[1] : (this == &D ? V_D_1_now[1] : V_T_1_now[1]),
					this == &H ? V_H_1_now[2] : (this == &D ? V_D_1_now[2] : V_T_1_now[2]),
					V_[0], V_[1], V_[2]);
				if (this == &D)
					V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
				else if (this == &T)
					V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
				if (Zone_ > 5)
				{
					std::cout << "Collsion error 1 in Ion" << endl;
				}
				if (MeshMode == 1)
				{
					CX_[Charge_].n_Add(XY_, collisionStatWeight());
					const double cx_stat_weight = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt_trace_;
					for (int i = 0; i < 3; i++)
						addCxVelocityBeforeGrid(XY_[0], XY_[1], i, 0, V_D_1_now[i], V_[i], cx_stat_weight);
					if (this == &D)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_[Charge_].Mu_Add(XY_, (-Dmass * ua_D_1[XY_[0]][XY_[1]]) * collisionStatWeight());
							CX_[Charge_].E_Add(XY_, -(1.5 * Ti[XY_[0]][XY_[1]] * qe + 0.5 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							CX_[Charge_].Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
							CX_[Charge_].E_Add(XY_, (-1.5 * Ti[XY_[0]][XY_[1]] * qe - 0.5 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
						}
					}
					if (this == &T)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_[Charge_].Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							CX_[Charge_].E_Add(XY_, -(1.5 * Ti[XY_[0]][XY_[1]] * qe + 0.5 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							CX_[Charge_].Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
							CX_[Charge_].E_Add(XY_, (-1.5 * Ti[XY_[0]][XY_[1]] * qe + -0.5 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
						}
					}
					// std::cout << Index_ << endl;
					setfate(0, 1, Index_); // CX with D
					// std::cout << name_ + " before CX V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					Init(2, 2);
					if (K_mu == 2)
					{
						V_temp2 = B[XY_[0]][XY_[1]][0] * V_1[0] + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2];
						CX_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
						CX_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
					}
					if (K_mu == 3)
					{
						if (this == &D)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * (V_1[0] - V_temp1) + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2] - V_temp1;
						}
						if (this == &T)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * (V_1[0] - V_temp1) + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2] - V_temp3;
						}
						CX_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
						if (V_temp2 < 0)
						{
							CX_[Charge_].E_Add(XY_, -(1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						else if (V_temp2 >= 0)
						{
							CX_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
					}
				}
				else if (MeshMode == 3)
				{
					CX_[Charge_].n_Add(XY_, collisionStatWeight());
					if (this == &D)
					{
						CX_[Charge_].Mu_Add(XY_, -Dmass * collisionStatWeight() * (CX_[Charge_].V_relative(0) * B[XY_[0]][XY_[1]][0] + CX_[Charge_].V_relative(1) * B[XY_[0]][XY_[1]][1] + CX_[Charge_].V_relative(2) * B[XY_[0]][XY_[1]][2]));
						CX_[Charge_].E_Add(XY_, -0.5 * Dmass * CX_[0].V_2_relative() * collisionStatWeight());
					}
					if (this == &T)
					{
						CX_[Charge_].Mu_Add(XY_, -Tmass * collisionStatWeight() * (CX_[Charge_].V_relative(0) * B[XY_[0]][XY_[1]][0] + CX_[Charge_].V_relative(1) * B[XY_[0]][XY_[1]][1] + CX_[Charge_].V_relative(2) * B[XY_[0]][XY_[1]][2]));
						CX_[Charge_].E_Add(XY_, -0.5 * Tmass * CX_[0].V_2_relative() * collisionStatWeight());
					}

					CX_[Charge_].n_Add(Tri_Index_, collisionStatWeight());
					if (this == &D)
					{
						CX_[Charge_].Mu_Add(Tri_Index_, -Dmass * collisionStatWeight() * (CX_[Charge_].V_relative(0) * B[XY_[0]][XY_[1]][0] + CX_[Charge_].V_relative(1) * B[XY_[0]][XY_[1]][1] + CX_[Charge_].V_relative(2) * B[XY_[0]][XY_[1]][2]));
						CX_[Charge_].E_Add(Tri_Index_, -0.5 * Dmass * CX_[0].V_2_relative() * collisionStatWeight());
					}
					if (this == &T)
					{
						CX_[Charge_].Mu_Add(Tri_Index_, -Tmass * collisionStatWeight() * (CX_[Charge_].V_relative(0) * B[XY_[0]][XY_[1]][0] + CX_[Charge_].V_relative(1) * B[XY_[0]][XY_[1]][1] + CX_[Charge_].V_relative(2) * B[XY_[0]][XY_[1]][2]));
						CX_[Charge_].E_Add(Tri_Index_, -0.5 * Tmass * CX_[0].V_2_relative() * collisionStatWeight());
					}
					for (int i = 0; i < 3; i++)
					{
						if (this == &H)
							SetV(i, V_H_1_now[i]);
						else if (this == &D)
							SetV(i, V_D_1_now[i]);
						else
							SetV(i, V_T_1_now[i]);
					}
					setfate(0, 1, Index_); // CX with D
				}
				CalTn();
				// std::cout << name_ + " after CX V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
				//  std::cout << "CX" << endl;
				//   std::cout << P->Tn() << '\t' << P->name() << endl;
				const double cx_stat_weight = Weight_ * (defer_flight_stats_ ? 1.0 : NumPar_now) * dt_trace_;
				for (int i = 0; i < 3; i++)
					addCxVelocityAfterGrid(XY_[0], XY_[1], i, 0, V_1[i], V_[i], cx_stat_weight);
				return;
			}
			else if (rand_one < (Ion_factor + CX_factor + CX_DT_factor) / sigma_all)
			{
				if (this == &D)
				{
					SampleIonVelocity(3);
					CX_DT_[Charge_].Set_V_relative(V_T_1_now[0], V_T_1_now[1], V_T_1_now[2], V_[0], V_[1], V_[2]);
					V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
				}
				else if (this == &T)
				{
					SampleIonVelocity(2);
					CX_DT_[Charge_].Set_V_relative(V_D_1_now[0], V_D_1_now[1], V_D_1_now[2], V_[0], V_[1], V_[2]);
					V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
				}
				// std::cout << "???" << endl;
				if (MeshMode == 1)
				{
					if (this == &D)
					{
						CX_DT_[Charge_].n_Add(XY_, collisionStatWeight());
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_DT_[Charge_].Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							CX_DT_[Charge_].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							CX_DT_[Charge_].Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
							CX_DT_[Charge_].E_Add(XY_, (-3. / 2 * Ti[XY_[0]][XY_[1]] * qe - 1. / 2 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
						}
						// std::cout << Index_ << endl;
						setfate(0, 1, 15); // CX with T
						// std::cout << name_ + " before CXDT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						Init(7, 2);
						if (K_mu == 2)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_1[0] + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2];
							CX_DT_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
							if (V_temp2 < 0)
								CX_DT_[Charge_].E_Add(XY_, -(1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								CX_DT_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						if (K_mu == 3)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_1[0] + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2] - ua_T_1[XY_[0]][XY_[1]];
							CX_DT_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
							if (V_temp2 < 0)
								CX_DT_[Charge_].E_Add(XY_, -(1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								CX_DT_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						P = &T;
						P->Particlefrom(this, 1, 0);
						P->CalTn();
						// std::cout << name_ + " after CXDT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						//  std::cout << P->Tn() << '\t' << P->name() << endl;
						return;
					}
					else if (this == &T)
					{
						CX_DT_[Charge_].n_Add(XY_, collisionStatWeight());
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_DT_[Charge_].Mu_Add(XY_, -Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
							CX_DT_[Charge_].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							CX_DT_[Charge_].Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
							CX_DT_[Charge_].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
						}
						// std::cout << Index_ << endl;
						setfate(0, 1, 3); // CX with D
						// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						Init(7, 2);
						if (K_mu == 2)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_1[0] + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2];
							CX_DT_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
							if (V_temp2 < 0)
								CX_DT_[Charge_].E_Add(XY_, -(1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								CX_DT_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						else if (K_mu == 3)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_1[0] + B[XY_[0]][XY_[1]][1] * V_1[1] + B[XY_[0]][XY_[1]][2] * V_1[2] - V_temp1;
							CX_DT_[Charge_].Mu_Add(XY_, mass_ * V_temp2 * collisionStatWeight());
							if (V_temp2 < 0)
								CX_DT_[Charge_].E_Add(XY_, -(1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								CX_DT_[Charge_].E_Add(XY_, (1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						P = &D;
						P->Particlefrom(this, 1, 0);
						P->CalTn();
						// std::cout << name_ + " after CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						//  std::cout << P->Tn() << '\t' << P->name() << endl;
						return;
					}
				}
				else if (MeshMode == 3)
				{
					CX_DT_[Charge_].n_Add(XY_, collisionStatWeight());
					if (K_mu == 3)
					{
						if (this == &D)
						{
							CX_DT_[Charge_].Mu_Add(XY_, collisionStatWeight() * (Dmass * V_temp1 - Tmass * (V_T_1_now[0] * B[XY_[0]][XY_[1]][0] + V_T_1_now[1] * B[XY_[0]][XY_[1]][1] + V_T_1_now[2] * B[XY_[0]][XY_[1]][2])));
							CX_DT_[Charge_].E_Add(XY_, 0.5 * collisionStatWeight() * (Dmass * (V_[1] * V_[1] + V_[1] * V_[1] + V_[2] * V_[2]) - Tmass * (V_T_1_now[1] * V_T_1_now[1] + V_T_1_now[1] * V_T_1_now[1] + V_T_1_now[2] * V_T_1_now[2])));
							for (int i = 0; i < 3; i++)
								SetV(i, V_T_1_now[i]);
						}
						if (this == &T)
						{
							CX_DT_[Charge_].Mu_Add(XY_, collisionStatWeight() * (Tmass * V_temp1 - Dmass * (V_D_1_now[0] * B[XY_[0]][XY_[1]][0] + V_D_1_now[1] * B[XY_[0]][XY_[1]][1] + V_D_1_now[2] * B[XY_[0]][XY_[1]][2])));
							CX_DT_[Charge_].E_Add(XY_, 0.5 * collisionStatWeight() * (Tmass * (V_[1] * V_[1] + V_[1] * V_[1] + V_[2] * V_[2]) - Dmass * (V_D_1_now[1] * V_D_1_now[1] + V_D_1_now[1] * V_D_1_now[1] + V_D_1_now[2] * V_D_1_now[2])));
							for (int i = 0; i < 3; i++)
								SetV(i, V_D_1_now[i]);
						}
					}

					CX_DT_[Charge_].n_Add(Tri_Index_, collisionStatWeight());
					if (K_mu == 3)
					{
						if (this == &D)
						{
							CX_DT_[Charge_].Mu_Add(Tri_Index_, collisionStatWeight() * (Dmass * V_temp1 - Tmass * (V_T_1_now[0] * B[XY_[0]][XY_[1]][0] + V_T_1_now[1] * B[XY_[0]][XY_[1]][1] + V_T_1_now[2] * B[XY_[0]][XY_[1]][2])));
							CX_DT_[Charge_].E_Add(Tri_Index_, 0.5 * collisionStatWeight() * (Dmass * (V_[1] * V_[1] + V_[1] * V_[1] + V_[2] * V_[2]) - Tmass * (V_T_1_now[1] * V_T_1_now[1] + V_T_1_now[1] * V_T_1_now[1] + V_T_1_now[2] * V_T_1_now[2])));
							for (int i = 0; i < 3; i++)
								SetV(i, V_T_1_now[i]);
						}
						if (this == &T)
						{
							CX_DT_[Charge_].Mu_Add(Tri_Index_, collisionStatWeight() * (Tmass * V_temp1 - Dmass * (V_D_1_now[0] * B[XY_[0]][XY_[1]][0] + V_D_1_now[1] * B[XY_[0]][XY_[1]][1] + V_D_1_now[2] * B[XY_[0]][XY_[1]][2])));
							CX_DT_[Charge_].E_Add(Tri_Index_, 0.5 * collisionStatWeight() * (Tmass * (V_[1] * V_[1] + V_[1] * V_[1] + V_[2] * V_[2]) - Dmass * (V_D_1_now[1] * V_D_1_now[1] + V_D_1_now[1] * V_D_1_now[1] + V_D_1_now[2] * V_D_1_now[2])));
							for (int i = 0; i < 3; i++)
								SetV(i, V_T_1_now[i]);
						}
					}
					setfate(0, 1, Index_); // CX with D
				}
			}
			else if (rand_one < (Ion_factor + CX_factor + CX_DT_factor + R_with_H_factor) / sigma_all)
			{
				if (MeshMode == 3)
				{
					if (this == &D)
					{
						R_with_H_[0].n_Add(Tri_Index_, collisionStatWeight());
						R_with_H_[0].Mu_Add(Tri_Index_, -collisionStatWeight() * Dmass * V_[0], -collisionStatWeight() * Dmass * V_[0], -collisionStatWeight() * Dmass * V_[0]);
						R_with_H_[0].E_Add(Tri_Index_, -(0.5 * Dmass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
						setfate(0, 9, 3); // CX with D
						// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 1);
						recordNeutralNeutralCollisionSinceLastCx(
							1, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H_[0].Mu_Add(Tri_Index_, +collisionStatWeight() * Dmass * V_[0], +collisionStatWeight() * Dmass * V_[0], +collisionStatWeight() * Dmass * V_[0]);
						R_with_H_[0].E_Add(Tri_Index_, +(0.5 * Dmass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
					}
					if (this == &T)
					{
						R_with_H_[0].n_Add(Tri_Index_, collisionStatWeight());
						R_with_H_[0].Mu_Add(Tri_Index_, -collisionStatWeight() * Tmass * V_[0], -collisionStatWeight() * Tmass * V_[0], -collisionStatWeight() * Tmass * V_[0]);
						R_with_H_[0].E_Add(Tri_Index_, -(0.5 * Tmass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
						setfate(0, 9, 15); // CX with D
						// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 1);
						recordNeutralNeutralCollisionSinceLastCx(
							1, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H_[0].Mu_Add(Tri_Index_, +collisionStatWeight() * Tmass * V_[0], +collisionStatWeight() * Tmass * V_[0], +collisionStatWeight() * Tmass * V_[0]);
						R_with_H_[0].E_Add(Tri_Index_, +(0.5 * Tmass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
					}
				}
			}
			else if (rand_one < (Ion_factor + CX_factor + CX_DT_factor + R_with_H_factor + R_with_H2_factor) / sigma_all)
			{
				if (MeshMode == 3)
				{
					if (this == &D)
					{
						R_with_H2_[0].n_Add(Tri_Index_, collisionStatWeight());
						R_with_H2_[0].Mu_Add(Tri_Index_, -collisionStatWeight() * D2mass * V_[0], -collisionStatWeight() * D2mass * V_[0], -collisionStatWeight() * D2mass * V_[0]);
						R_with_H2_[0].E_Add(Tri_Index_, -(0.5 * D2mass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
						setfate(0, 9, 4); // CX with D
						// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 2);
						recordNeutralNeutralCollisionSinceLastCx(
							2, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H2_[0].Mu_Add(Tri_Index_, +collisionStatWeight() * D2mass * V_[0], +collisionStatWeight() * D2mass * V_[0], +collisionStatWeight() * D2mass * V_[0]);
						R_with_H2_[0].E_Add(Tri_Index_, +(0.5 * D2mass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
					}
					if (this == &T)
					{
						R_with_H2_[0].n_Add(Tri_Index_, collisionStatWeight());
						R_with_H2_[0].Mu_Add(Tri_Index_, -collisionStatWeight() * T2mass * V_[0], -collisionStatWeight() * T2mass * V_[0], -collisionStatWeight() * T2mass * V_[0]);
						R_with_H2_[0].E_Add(Tri_Index_, -(0.5 * T2mass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
						setfate(0, 9, 16); // CX with D
						// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 2);
						recordNeutralNeutralCollisionSinceLastCx(
							2, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H2_[0].Mu_Add(Tri_Index_, +collisionStatWeight() * T2mass * V_[0], +collisionStatWeight() * T2mass * V_[0], +collisionStatWeight() * T2mass * V_[0]);
						R_with_H2_[0].E_Add(Tri_Index_, +(0.5 * T2mass * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]) * collisionStatWeight()));
					}
				}
			}
		}
	}
	else if (this == &H2 || this == &D2 || this == &T2)
	{
		if (MeshMode == 1)
		{
			Ion_factor = Ion_[0].cs(XY_, Zone_);
			if (K_Tn == 1)
			{
				CX_factor = CX_[0].cs_now();
				Ela_factor = Ela_[0].cs_now();
				CX_DT_factor = CX_DT_[0].cs_now();
				Ela_DT_factor = Ela_DT_[0].cs_now();
			}
			if (K_Tn == 2)
			{
				CX_factor = CX_[0].cs(XY_, Zone_);
				Ela_factor = Ela_[0].cs(XY_, Zone_);
				CX_DT_factor = CX_DT_[0].cs(XY_, Zone_);
				Ela_DT_factor = Ela_DT_[0].cs(XY_, Zone_);
			}
			MAR_factor = MAR_[0].cs(XY_[0], XY_[1]);
			Diss1_factor = Diss1_[0].cs(XY_[0], XY_[1]);
			Diss2_factor = Diss2_[0].cs(XY_[0], XY_[1]);
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].cs(XY_[0], XY_[1]);
		}
		else if (MeshMode == 3)
		{
			if (Zone_ < 6)
			{
				Ion_factor = Ion_[0].cs(Tri_Index_);
				if (K_Tn == 1)
				{
					CX_factor = CX_[0].cs_now();
					Ela_factor = Ela_[0].cs_now();
					if (K_DT)
					{
						CX_DT_factor = CX_DT_[0].cs_now();
						Ela_DT_factor = Ela_DT_[0].cs_now();
					}
					else
					{
						CX_DT_factor = 0.;
						Ela_DT_factor = 0.;
					}
				}
				if (K_Tn == 2)
				{
					CX_factor = CX_[0].cs(Tri_Index_);
					Ela_factor = Ela_[0].cs(Tri_Index_);
					if (K_DT)
					{
						CX_DT_factor = CX_DT_[0].cs(Tri_Index_);
						Ela_DT_factor = Ela_DT_[0].cs(Tri_Index_);
					}
					else
					{
						CX_DT_factor = 0.;
						Ela_DT_factor = 0.;
					}
				}
				MAR_factor = MAR_[0].cs(Tri_Index_);
				Diss1_factor = Diss1_[0].cs(Tri_Index_);
				Diss2_factor = Diss2_[0].cs(Tri_Index_);
				for (int i = 0; i < 3; i++)
					DS_factor[i] = DS_[1][i].cs(Tri_Index_);
			}
			else
			{
				Ion_factor = 0;
				CX_factor = 0;
				Ela_factor = 0;
				CX_DT_factor = 0;
				Ela_DT_factor = 0;
				MAR_factor = 0;
				Diss1_factor = 0;
				Diss2_factor = 0;
			}
			R_with_H_factor = K_NNCs ? R_with_H_[0].cs(Tri_Index_) : 0.;
			R_with_H2_factor = K_NNCs ? R_with_H2_[0].cs(Tri_Index_) : 0.;
		}
		double T_D_0_temp;
		double Sum_factor[10] = {0.}, rand_one = Tools::Random();
		int Num_Collision_D2 = 10;
		Sum_factor[0] = Ion_factor;
		Sum_factor[1] = Sum_factor[0] + 0.; // MAR_factor;
		Sum_factor[2] = Sum_factor[1] + Diss1_factor;
		Sum_factor[3] = Sum_factor[2] + Diss2_factor;
		Sum_factor[4] = Sum_factor[3] + CX_factor;
		Sum_factor[5] = Sum_factor[4] + Ela_factor;
		Sum_factor[6] = Sum_factor[5] + CX_DT_factor;
		Sum_factor[7] = Sum_factor[6] + Ela_DT_factor;
		Sum_factor[8] = Sum_factor[7] + R_with_H_factor;
		Sum_factor[9] = Sum_factor[8] + R_with_H2_factor;

		if (Charge_ == 0)
		{
			double rand_temp, Var_temp;
			if (K_flight == 1)
			{
				rand_temp = 0;
				Var_temp = 1;
			}
			else if (K_flight == 2)
			{
				rand_temp = Tools::Random();
				Var_temp = CollProb();
			}
			else if (K_flight == 3)
			{
				rand_temp = Tools::Random();
				if (K_Tn == 1)
				{
					Var_temp = lambda_min_[0] / lambda_now_;
				}
				else if (K_Tn == 2)
				{
					Var_temp = lambda_min_[0] / lambda_[XY_[0]][XY_[1]][0];
				}
				// std::cout << "CollProb: " << rand_temp << " " << Var_temp << endl;
			}
			if (rand_temp < Var_temp)
			{
				int i = 0;
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					Ion_[0].n_Add(XY_, collisionStatWeight());
					if (MeshMode == 3)
					{
						Ion_[0].n_Add(Tri_Index_, collisionStatWeight());
					}
					scorePlasmaSource(Ion_[0], 0., 0., MolecularCard::IonEElec * qe);
					// Init(); // electron collision
					setfate(0, 5, Index_);
					T_D_0_temp = 0;
					if (!K_D2Flight)
					{
						double neutral_energy_eV = 0.0;
						const int neutral_multiplicity = H2PCollCal(&neutral_energy_eV);
						if (neutral_multiplicity <= 0)
						{
							Weight_ = 0;
							return;
						}

						if (this == &H2)
							P = &H;
						else if (this == &D2)
							P = &D;
						else if (this == &T2)
							P = &T;

						const double neutral_mass = this == &D2 ? Dmass : (this == &T2 ? Tmass : Hmass);
						Vector3 v_H2(V_[0], V_[1], V_[2]);
						Vector3 v_H = calculate_dissociation_velocity(
							v_H2, 2.0 * neutral_energy_eV, neutral_mass);
						V_[0] = v_H.x;
						V_[1] = v_H.y;
						V_[2] = v_H.z;
						P->Particlefrom(this, neutral_multiplicity, 0);
						return;
					}
					else
					{
						Charge_ = 1;
						// Diagnostic audit: Ion_D2 preserves the pre-ionization D2
						// neutral velocity in V_ and projects it into V_Charge_.
						VtoVcharge();
						markD2pJustCreated(false);
						return;
					}

					if (K_test1 || K_test2)
					{
						std::cout << "coll_1 Ion" << endl;
					}
				}
				else if (rand_one < Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					MAR_[0].n_Add(XY_, collisionStatWeight());
					if (MeshMode == 3)
					{
						MAR_[0].n_Add(Tri_Index_, collisionStatWeight());
					}
					if (this == &H2)
						P = &H;
					else if (this == &D2)
						P = &D;
					else if (this == &T2)
						P = &T;
					P->Particlefrom(this, 3, 0);
					P->setfate(0, 6, this->Index_);
					// P->Init(6);

					if (K_test1)
					{
						std::cout << "coll_2 Mar" << endl;
					}
					// PartoPar_Temp.store(this, 3, &D, 0);
					return;
				}
				else if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss1_[0].n_Add(XY_, collisionStatWeight());
					if (MeshMode == 3)
					{
						Diss1_[0].n_Add(Tri_Index_, collisionStatWeight());
					}
					scorePlasmaSource(Diss1_[0], 0., 0., MolecularCard::Diss1EElec * qe);
					if (this == &H2)
						P = &H;
					else if (this == &D2)
						P = &D;
					else if (this == &T2)
						P = &T;

					Vector3 v_H2(V_[0], V_[1], V_[2]); // 假设分子沿 X 轴运动
					const double neutral_mass = this == &D2 ? Dmass : (this == &T2 ? Tmass : Hmass);
					Vector3 v_H = calculate_dissociation_velocity(v_H2, MolecularCard::Diss1EHeavy, neutral_mass);
					V_[0] = v_H.x;
					V_[1] = v_H.y;
					V_[2] = v_H.z;
					P->Particlefrom(this, 2, 0);
					P->setfate(0, 7, this->Index_);
					// P->Init(6);

					if (K_test1 || K_test2)
					{
						std::cout << "coll_3 Diss" << endl;
					}
					// PartoPar_Temp.store(this, 2, &D, 0);
					return;
				}
				else if (rand_one < Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					// AMJUEL H.4 2.2.10, e + D2 -> D + D+ + 2e (MolecularCard): the ion takes half the molecule's
					// momentum and E0 / 2 + EHEAVY / 2; the atom leaves with the same share, isotropic in the
					// centre-of-mass frame. Scored before V_ is replaced by the atom's velocity.
					const double atom_mass = this == &D2 ? Dmass : (this == &T2 ? Tmass : Hmass);
					const double v_par = Zone_ < 6 ? B[XY_[0]][XY_[1]][0] * V_[0] + B[XY_[0]][XY_[1]][1] * V_[1] + B[XY_[0]][XY_[1]][2] * V_[2] : 0.;
					const double e0 = 0.5 * mass_ * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]);
					Diss2_[0].n_Add(XY_, collisionStatWeight());
					if (MeshMode == 3)
						Diss2_[0].n_Add(Tri_Index_, collisionStatWeight());
					scorePlasmaSource(Diss2_[0], atom_mass * v_par, 0.5 * e0 + 0.5 * MolecularCard::Diss2EHeavy * qe,
									  MolecularCard::Diss2EElec * qe);
					Vector3 v_H = calculate_dissociation_velocity(Vector3(V_[0], V_[1], V_[2]), MolecularCard::Diss2EHeavy, atom_mass);
					V_[0] = v_H.x;
					V_[1] = v_H.y;
					V_[2] = v_H.z;
					if (this == &H2)
						P = &H;
					else if (this == &D2)
						P = &D;
					else if (this == &T2)
						P = &T;

					P->Particlefrom(this, 1, 0);
					P->CalTn();
					P->setfate(0, 8, this->Index_);
					// P->Init(6);
					if (K_test1)
					{
						std::cout << "coll_4 Diss2" << endl;
					}
					// PartoPar_Temp.store(this, 1, &D, 0);
					// Weight_ = 0;
					return;
				}
				else if (rand_one < Sum_factor[4] / Sum_factor[Num_Collision_D2 - 1])
				{
					if (this == &H2)
						SampleIonVelocity(1);
					else if (this == &D2)
						SampleIonVelocity(2);
					else
						SampleIonVelocity(3);
					if (this == &D2)
						V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
					else if (this == &T2)
						V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
					if (MeshMode == 1)
					{
						CX_[0].n_Add(XY_, collisionStatWeight());
						if (this == &D2)
						{
							if (K_mu == 1 || K_Vi == 2)
							{
								CX_[0].Mu_Add(XY_, -Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
								CX_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
							}
							else if (K_mu == 2 || K_mu == 3)
							{
								CX_[0].Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
								CX_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
							}
						}
						else if (this == &T2)
						{
							if (K_mu == 1 || K_Vi == 2)
							{
								CX_[0].Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
								CX_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
							}
							else if (K_mu == 2 || K_mu == 3)
							{
								CX_[0].Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
								CX_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
							}
						}
					}
					if (MeshMode == 3)
					{
						// AMJUEL H.2 3.2.3, D2 + D+ -> D + D2+ (ISCDE 1001): the D+ partner, drawn from the drifting
						// Maxwellian, is lost with its momentum and 1/2 m v_i^2 (v_i already carries the thermal part);
						// the D2+ keeps the molecule's velocity and its products are scored in H2PCollCal.
						const double *v_ion = this == &T2 ? V_T_1_now.data() : (this == &H2 ? V_H_1_now.data() : V_D_1_now.data());
						const double ion_mass = this == &T2 ? Tmass : (this == &H2 ? Hmass : Dmass);
						const std::vector<double> &b = B[XY_[0]][XY_[1]];
						CX_[0].n_Add(XY_, collisionStatWeight());
						CX_[0].n_Add(Tri_Index_, collisionStatWeight());
						scorePlasmaSource(CX_[0], -ion_mass * (b[0] * v_ion[0] + b[1] * v_ion[1] + b[2] * v_ion[2]),
										  -0.5 * ion_mass * (v_ion[0] * v_ion[0] + v_ion[1] * v_ion[1] + v_ion[2] * v_ion[2]), 0.);
					}

					setfate(0, 1, Index_);
					// std::cout << name_ + " before CX V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					// Init(2, 1);
					CalTn();

					if (!K_D2Flight)
					{
						double neutral_energy_eV = 0.0;
						const int d2p_neutral_multiplicity = H2PCollCal(&neutral_energy_eV);
						if (d2p_neutral_multiplicity < 0)
						{
							Weight_ = 0.0;
							return;
						}
						const int neutral_multiplicity = 1 + d2p_neutral_multiplicity;

						if (this == &H2)
							P = &H;
						else if (this == &D2)
							P = &D;
						else if (this == &T2)
							P = &T;

						if (Tools::Random() * neutral_multiplicity < 1)
						{
							if (this == &H2)
							{
								V_[0] = V_H_1_now[0];
								V_[1] = V_H_1_now[1];
								V_[2] = V_H_1_now[2];
								Tn_ = Ti[XY_[0]][XY_[1]];
							}
							if (this == &D2)
							{
								V_[0] = V_D_1_now[0];
								V_[1] = V_D_1_now[1];
								V_[2] = V_D_1_now[2];
								Tn_ = Ti[XY_[0]][XY_[1]];
							}
							if (this == &T2)
							{
								V_[0] = V_T_1_now[0];
								V_[1] = V_T_1_now[1];
								V_[2] = V_T_1_now[2];
								Tn_ = Ti[XY_[0]][XY_[1]];
							}
						}
						else
						{
							const double neutral_mass = this == &D2 ? Dmass : (this == &T2 ? Tmass : Hmass);
							Vector3 v_H2(V_[0], V_[1], V_[2]);
							Vector3 v_H = calculate_dissociation_velocity(
								v_H2, 2.0 * neutral_energy_eV, neutral_mass);
							V_[0] = v_H.x;
							V_[1] = v_H.y;
							V_[2] = v_H.z;
						}
						P->Particlefrom(this, neutral_multiplicity, 0);
						P->CalTn();
						return;
					}
					else
					{
						const double sample_probability = 0.5;
						if (Tools::Random() < sample_probability)
						{
							Weight_ /= sample_probability;
							Charge_ = 1;
							VtoVcharge();
							markD2pJustCreated(true);
						}
						else
						{
							Weight_ /= (1.0 - sample_probability);
							if (this == &H2)
								P = &H;
							else if (this == &D2)
								P = &D;
							else if (this == &T2)
								P = &T;
							P->Particlefrom(this, 1, 0);
							for (int i = 0; i < 3; ++i)
								P->SetV(i, V_2[i]);
							P->setfate(0, 1, Index_);
							P->CalTn();
							return;
						}
						// std::cout << name_ + " after CX V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						if (K_test1 || K_test2)
						{
							std::cout << "CX: " << X_[0] << ',' << X_[1] << '\t' << X_new_[0] << ',' << X_new_[1] << endl;
						}
						if (K_test1)
						{
							std::cout << "coll_5 CX" << endl;
						}
						return;
					}
				}
				else if (rand_one < Sum_factor[5] / Sum_factor[Num_Collision_D2 - 1])
				{
					const int elastic_isotope = this == &H2 ? 1 : (this == &D2 ? 2 : 3);
					const double elastic_scattering_cosine =
						SampleD2ElasticScatteringCosine(elastic_isotope);
					if (this == &D2)
						V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
					else if (this == &T2)
						V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
					if (MeshMode == 1)
					{
						Ela_[0].n_Add(XY_, collisionStatWeight());
						if (this == &D2)
						{
							if (K_mu == 1 || K_Vi == 2)
							{
								Ela_[0].Mu_Add(XY_, -Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
								Ela_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
							}
							else if (K_mu == 2)
							{
								Ela_[0].Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
								Ela_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
							}
						}
						else if (this == &T2)
						{
							if (K_mu == 1 || K_Vi == 2)
							{
								Ela_[0].Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
								Ela_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
							}
							else if (K_mu == 2)
							{
								Ela_[0].Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
								Ela_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
							}
						}
						setfate(0, 9, Index_);
						// std::cout << name_ + " before Ela V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
						Init(2, 1, elastic_scattering_cosine);
						if (K_mu == 2)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2];
							if (this == &D2)
							{
								Ela_[0].Mu_Add(XY_, Dmass * V_temp2 * collisionStatWeight());
								if (V_temp2 < 0)
									Ela_[0].E_Add(XY_, -(1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
								else
									Ela_[0].E_Add(XY_, (1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							}
							else if (this == &T2)
							{
								Ela_[0].Mu_Add(XY_, Tmass * V_temp2 * collisionStatWeight());
								if (V_temp2 < 0)
									Ela_[0].E_Add(XY_, -(1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
								else
									Ela_[0].E_Add(XY_, (1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							}
						}
						else if (K_mu == 3)
						{
							if (this == &D2)
							{
								V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2] - V_temp1;
								Ela_[0].Mu_Add(XY_, Dmass * V_temp2 * collisionStatWeight());
								if (V_temp2 * ua_D_1[XY_[0]][XY_[1]] < 0)
									Ela_[0].E_Add(XY_, -(1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
								else
									Ela_[0].E_Add(XY_, (1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							}
							else if (this == &T2)
							{
								V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2] - V_temp3;
								Ela_[0].Mu_Add(XY_, Tmass * V_temp2 * collisionStatWeight());
								if (V_temp2 * ua_T_1[XY_[0]][XY_[1]] < 0)
									Ela_[0].E_Add(XY_, -(1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
								else
									Ela_[0].E_Add(XY_, (1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							}
						}
					}
					else if (MeshMode == 3)
					{
						// the partner drawn in SampleD2ElasticScatteringCosine gives up v_i and leaves with V_2
						// (Init(2, 1, ...)); both carry 1/2 m v^2 (v_i already contains the thermal part)
						const double *v_ion = this == &T2 ? V_T_1_now.data() : (this == &H2 ? V_H_1_now.data() : V_D_1_now.data());
						const double ion_mass = this == &T2 ? Tmass : (this == &H2 ? Hmass : Dmass);
						const std::vector<double> &b = B[XY_[0]][XY_[1]];
						Ela_[0].n_Add(XY_, collisionStatWeight());
						Ela_[0].n_Add(Tri_Index_, collisionStatWeight());
						scorePlasmaSource(Ela_[0], -ion_mass * (b[0] * v_ion[0] + b[1] * v_ion[1] + b[2] * v_ion[2]),
										  -0.5 * ion_mass * (v_ion[0] * v_ion[0] + v_ion[1] * v_ion[1] + v_ion[2] * v_ion[2]), 0.);
						setfate(0, 9, Index_);
						Init(2, 1, elastic_scattering_cosine);
						scorePlasmaSource(Ela_[0], ion_mass * (b[0] * V_2[0] + b[1] * V_2[1] + b[2] * V_2[2]),
										  0.5 * ion_mass * (V_2[0] * V_2[0] + V_2[1] * V_2[1] + V_2[2] * V_2[2]), 0.);
					}

					CalTn();
					// std::cout << name_ + " after Ela V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					if (K_test1 || K_test2)
					{
						std::cout << "coll_6 ela" << endl;
					}
					return;
				}
				else if (rand_one < Sum_factor[6] / Sum_factor[Num_Collision_D2 - 1])
				{
					if (this == &D2)
					{
						SampleIonVelocity(3);
						V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
					}
					else if (this == &T2)
					{
						SampleIonVelocity(2);
						V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
					}
					CX_DT_[0].n_Add(XY_, collisionStatWeight());
					if (this == &D2)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_DT_[0].Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							CX_DT_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2 || K_mu == 3)
						{
							CX_DT_[0].Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
							CX_DT_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
						}
					}
					else if (this == &T2)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							CX_DT_[0].Mu_Add(XY_, -Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
							CX_DT_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2 || K_mu == 3)
						{
							CX_DT_[0].Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
							CX_DT_[0].E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
						}
					}
					// std::cout << name_ + " before CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					setfate(0, 1, Index_);
					Init(7, 1);
					CalTn();
					const double sample_probability = 0.5;
					if (Tools::Random() < sample_probability)
					{
						Weight_ /= sample_probability;
						Charge_ = 1;
					}
					else
					{
						Weight_ /= (1.0 - sample_probability);
						if (this == &H2)
							P = &H;
						else if (this == &D2)
							P = &T;
						else if (this == &T2)
							P = &D;
						P->Particlefrom(this, 1, 0);
						for (int i = 0; i < 3; ++i)
							P->SetV(i, V_2[i]);
						P->setfate(0, 1, Index_);
						P->CalTn();
						return;
					}
					// std::cout << name_ + " after CX_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					if (K_test1 || K_test2)
					{
						std::cout << "CX: " << X_[0] << ',' << X_[1] << '\t' << X_new_[0] << ',' << X_new_[1] << endl;
					}
					if (K_test1)
					{
						std::cout << "coll_7 CX_DT" << endl;
					}
				}
				else if (rand_one < Sum_factor[7] / Sum_factor[Num_Collision_D2 - 1])
				{
					if (this == &D2)
					{
						SampleIonVelocity(3);
						V_temp3 = B[XY_[0]][XY_[1]][0] * V_T_1_now[0] + B[XY_[0]][XY_[1]][1] * V_T_1_now[1] + B[XY_[0]][XY_[1]][2] * V_T_1_now[2];
					}
					else if (this == &T2)
					{
						SampleIonVelocity(2);
						V_temp1 = B[XY_[0]][XY_[1]][0] * V_D_1_now[0] + B[XY_[0]][XY_[1]][1] * V_D_1_now[1] + B[XY_[0]][XY_[1]][2] * V_D_1_now[2];
					}
					Ela_DT_.begin()->n_Add(XY_, collisionStatWeight());
					if (this == &D2)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							Ela_DT_.begin()->Mu_Add(XY_, -Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							Ela_DT_.begin()->E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(ua_T_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							Ela_DT_.begin()->Mu_Add(XY_, -Tmass * V_temp3 * collisionStatWeight());
							Ela_DT_.begin()->E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Tmass * Tools::sqr(V_temp3)) * collisionStatWeight());
						}
					}
					else if (this == &T2)
					{
						if (K_mu == 1 || K_Vi == 2)
						{
							Ela_DT_.begin()->Mu_Add(XY_, -Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
							Ela_DT_.begin()->E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						else if (K_mu == 2)
						{
							Ela_DT_.begin()->Mu_Add(XY_, -Dmass * V_temp1 * collisionStatWeight());
							Ela_DT_.begin()->E_Add(XY_, -(3. / 2 * Ti[XY_[0]][XY_[1]] * qe + 1. / 2 * Dmass * Tools::sqr(V_temp1)) * collisionStatWeight());
						}
					}
					setfate(0, 9, Index_);
					// std::cout << name_ + " before Ela_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					Init(7, 1);
					if (K_mu == 2)
					{
						V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2];
						if (this == &D2)
						{
							Ela_DT_[Charge_].Mu_Add(XY_, Tmass * V_temp2 * collisionStatWeight());
							Ela_DT_[Charge_].E_Add(XY_, (1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						else if (this == &T2)
						{
							Ela_DT_[Charge_].Mu_Add(XY_, Dmass * V_temp2 * collisionStatWeight());
							Ela_DT_[Charge_].E_Add(XY_, (1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
					}
					if (K_mu == 3)
					{
						if (this == &D2)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2] - V_temp3;
							Ela_DT_[Charge_].Mu_Add(XY_, Tmass * V_temp2 * collisionStatWeight());
							if (V_temp2 * ua_T_1[XY_[0]][XY_[1]] < 0)
								Ela_DT_[Charge_].E_Add(XY_, -(1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								Ela_DT_[Charge_].E_Add(XY_, (1. / 2 * Tmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
						else if (this == &T2)
						{
							V_temp2 = B[XY_[0]][XY_[1]][0] * V_2[0] + B[XY_[0]][XY_[1]][1] * V_2[1] + B[XY_[0]][XY_[1]][2] * V_2[2] - V_temp1;
							Ela_DT_[Charge_].Mu_Add(XY_, Dmass * V_temp2 * collisionStatWeight());
							if (V_temp2 * ua_D_1[XY_[0]][XY_[1]] < 0)
								Ela_DT_[Charge_].E_Add(XY_, -(1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							else
								Ela_DT_[Charge_].E_Add(XY_, (1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
						}
					}
					// std::cout << name_ + " after Ela_DT V: " << V_[0] << ", " << V_[1] << ", " << V_[2] << " T: " << Tn_ << endl;
					CalTn();
					if (K_test1 || K_test2)
					{
						std::cout << "coll_8 ela_DT" << endl;
					}
					return;
				}
				else if (rand_one < Sum_factor[8] / Sum_factor[Num_Collision_D2 - 1])
				{
					if (MeshMode == 3)
					{
						const double stat_weight = collisionStatWeight();
						const int background_source =
							(this == &H || this == &H2) ? 13 : ((this == &D || this == &D2) ? 3 : 15);
						R_with_H_[0].n_Add(Tri_Index_, stat_weight);
						R_with_H_[0].Mu_Add(Tri_Index_, -stat_weight * mass_ * V_[0],
												 -stat_weight * mass_ * V_[1],
												 -stat_weight * mass_ * V_[2]);
						R_with_H_[0].E_Add(Tri_Index_, -0.5 * mass_ *
							(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) * stat_weight);
						setfate(0, 9, background_source);
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 1);
						recordNeutralNeutralCollisionSinceLastCx(
							1, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H_[0].Mu_Add(Tri_Index_, stat_weight * mass_ * V_[0],
												 stat_weight * mass_ * V_[1],
												 stat_weight * mass_ * V_[2]);
						R_with_H_[0].E_Add(Tri_Index_, 0.5 * mass_ *
							(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) * stat_weight);
						CalTn();
						return;
					}
				}
				else if (rand_one < Sum_factor[9] / Sum_factor[Num_Collision_D2 - 1])
				{
					if (MeshMode == 3)
					{
						const double stat_weight = collisionStatWeight();
						const int background_source =
							(this == &H || this == &H2) ? 14 : ((this == &D || this == &D2) ? 4 : 16);
						R_with_H2_[0].n_Add(Tri_Index_, stat_weight);
						R_with_H2_[0].Mu_Add(Tri_Index_, -stat_weight * mass_ * V_[0],
												  -stat_weight * mass_ * V_[1],
												  -stat_weight * mass_ * V_[2]);
						R_with_H2_[0].E_Add(Tri_Index_, -0.5 * mass_ *
							(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) * stat_weight);
						setfate(0, 9, background_source);
						const double lineage_energy_before_eV =
							0.5 * mass_ * (Tools::sqr(V_[0]) +
								Tools::sqr(V_[1]) + Tools::sqr(V_[2])) / qe;
						Init(9, 2);
						recordNeutralNeutralCollisionSinceLastCx(
							2, lineage_energy_before_eV, 1.5 * Tn_);
						R_with_H2_[0].Mu_Add(Tri_Index_, stat_weight * mass_ * V_[0],
												  stat_weight * mass_ * V_[1],
												  stat_weight * mass_ * V_[2]);
						R_with_H2_[0].E_Add(Tri_Index_, 0.5 * mass_ *
							(Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])) * stat_weight);
						CalTn();
						return;
					}
				}
			}
		}
		if (Charge_ == 1)
		{
			// std::cout << X_[0] << '\t' << X_[1] << '\t' << name_ << '\t';
			// std::cout << XY_[0] << '\t' << XY_[1] << '\t' << Zone_ << endl;
			addDensityStatGrid(XY_[0], XY_[1], Charge_, collisionStatWeight() * dt);
			double Sum_factor[10] = {0.}, rand_one = Tools::Random(), rand_temp;
			if (K_flight == 1 || !K_D2Flight || K_flight == 3)
				rand_temp = -1;
			else
				rand_temp = Tools::Random();
			int Num_Collision_D2 = 3;
			Sum_factor[0] = DS_factor[0];
			Sum_factor[1] = Sum_factor[0] + DS_factor[1];
			Sum_factor[2] = Sum_factor[1] + DS_factor[2];
			/*for (int i = 0; i < 3; i++)
			{
				std::cout << Sum_factor[i] << " ";
			}*/
			// std::cout << endl;
			// std::cout << CollProb() << endl;
			if (rand_temp < CollProb())
			{
				V_temp2 = B[XY_[0]][XY_[1]][0] * V_[0] + B[XY_[0]][XY_[1]][1] * V_[1] + B[XY_[0]][XY_[1]][2] * V_[2];
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][0].n_Add(XY_, collisionStatWeight());
					if (K_mu == 1)
					{
						if (this == &D2)
						{
							DS_[1][0].Mu_Add(XY_, 2. * Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
							DS_[1][0].E_Add(XY_, 2. * (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
						if (this == &T2)
						{
							DS_[1][0].Mu_Add(XY_, 2. * Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							DS_[1][0].E_Add(XY_, 2. * (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
						}
					}
					else if (K_mu == 2 || K_mu == 3)
					{
						DS_[1][0].Mu_Add(XY_, 2. * Dmass * V_temp2 * collisionStatWeight());
						DS_[1][0].E_Add(XY_, 2 * (3. / 2 * Tn_ * qe + 1. / 2 * mass_ * (Tools::sqr(V_temp2))) * collisionStatWeight());
					}
					Charge_ = 0;
					Weight_ = 0;
					if (K_test1 || K_test2)
					{
						std::cout << "coll_7 DS1" << endl;
					}
					return;
				}
				else if (rand_one < Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][1].n_Add(XY_, collisionStatWeight());
					if (K_mu == 1)
					{
						if (this == &D2)
						{
							DS_[1][1].Mu_Add(XY_, Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
							DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_D_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
						}
						if (this == &T2)
						{
							DS_[1][1].Mu_Add(XY_, Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
							DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_T_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
						}
					}
					else if (K_mu == 2 || K_mu == 3)
						if (this == &H2)
						{
							DS_[1][1].Mu_Add(XY_, Hmass * V_temp2 * collisionStatWeight());
							DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							P = &H;
						}
						else if (this == &D2)
						{
							DS_[1][1].Mu_Add(XY_, Dmass * V_temp2 * collisionStatWeight());
							DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							P = &D;
						}
						else if (this == &T2)
						{
							DS_[1][1].Mu_Add(XY_, Tmass * V_temp2 * collisionStatWeight());
							DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(V_temp2))) * collisionStatWeight());
							P = &T;
						}
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 11, Index_);
					P->Init(6);
					Charge_ = 0;
					Weight_ = 0;
					if (K_test1 || K_test2)
					{
						std::cout << "coll_8 DS2" << endl;
					}
					return;
				}
				else if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][2].n_Add(XY_, collisionStatWeight());
					if (this == &H2)
						P = &H;
					if (this == &D2)
						P = &D;
					if (this == &T2)
						P = &T;
					P->Particlefrom(this, 2, 0);
					P->setfate(0, 12, Index_);
					P->Init(6);
					if (K_test1 || K_test2)
					{
						std::cout << "coll_9 DS3" << endl;
					}
					return;
				}
			}
			if (!K_D2Flight)
			{
				Charge_ = 0;
				return;
			}
			/*else
			{
					if (PartoPar_Temp.ifstore())
							PartoPar_Temp.store(this, 1, this, Charge_);
			}*/
			// if (PartoPar_Temp.ifstore() == 0)
		}
	}
	else if (this == &CD4)
	{
		Ion_factor = Ion_.begin()->cs(XY_, Zone_);
		CX_factor = CX_.begin()->cs(XY_, Zone_);
		if (Zone_ == 1)
		{
			Diss1_factor = Diss1_[0].Cor_cs();
			Diss2_factor = Diss2_[0].Cor_cs();
			for (int i = 0; i < 4; i++)
				DS_factor[i] = DS_[1][i].Cor_cs();
		}
		else if (Zone_ == 6)
		{
			Diss1_factor = 0;
			Diss2_factor = 0;
			for (int i = 0; i < 4; i++)
				DS_factor[i] = 0;
		}
		else
		{
			Diss1_factor = Diss1_[0].cs(XY_[0], XY_[1]);
			Diss2_factor = Diss2_[0].cs(XY_[0], XY_[1]);
			for (int i = 0; i < 4; i++)
				DS_factor[i] = DS_[1][i].cs(XY_[0], XY_[1]);
		}
		if (Charge_ == 0)
		{
			double Sum_factor[4] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 4;
			Sum_factor[0] = Ion_factor;
			Sum_factor[1] = Sum_factor[0] + CX_factor;
			Sum_factor[2] = Sum_factor[1] + Diss1_factor;
			Sum_factor[3] = Sum_factor[2] + Diss2_factor;
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					Ion_.begin()->n_Add(XY_, collisionStatWeight());
					Charge_ = 1;
					setfate(0, 5, 5);
					return;
				}
				else if (rand_one < Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					CX_.begin()->n_Add(XY_, collisionStatWeight());
					Init(2, 1);
					Charge_ = 1;
					setfate(0, 1, 5);
					CalTn();
					PartoPar_Temp.store(this, 1, &D, V_2, 1, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 1, &H, V_2, 1, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 1, &D, V_2, 1, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 1, &T, V_2, 1, 5, 0);*/
					return;
				}
				if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss1_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 7, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 1, &H, V_, 7, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 1, &D, V_, 7, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 1, &T, V_, 7, 5, 0);*/
					P = &CD3;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 7, 5);
					P->Init(6);
					return;
				}
				if (rand_one < Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss2_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 14, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 1, &H, V_, 14, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 1, &D, V_, 14, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 1, &T, V_, 14, 5, 0);*/
					P = &CD3;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 8, 5);
					P->Init(6);
					return;
				}
			}
		}
		else if (Charge_ == 1)
		{
			double Sum_factor[4] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 4;
			Sum_factor[0] = DS_factor[0];
			Sum_factor[1] = DS_factor[1] + Sum_factor[0];
			Sum_factor[2] = DS_factor[2] + Sum_factor[1];
			Sum_factor[3] = DS_factor[3] + Sum_factor[2];
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][0].n_Add(XY_, collisionStatWeight());
					P = &CD3;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 10, 5);
					P->Init(6);
					return;
				}
				if (rand_one < Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][1].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 11, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 1, &H, V_, 11, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 1, &D, V_, 11, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 1, &T, V_, 11, 5, 0);*/
					P = &CD3;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 11, 5);
					P->Init(6);
					return;
				}
				if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][2].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 12, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 1, &H, V_, 12, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 1, &D, V_, 12, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 1, &T, V_, 12, 5, 0);*/
					P = &CD3;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 12, 5);
					P->Init(6);
					return;
				}
				if (rand_one < Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][3].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 2, &D, V_, 13, 5, 0);
					/*if (K_H)
						PartoPar_Temp.store(this, 2, &H, V_, 13, 5, 0);
					if (K_D)
						PartoPar_Temp.store(this, 2, &D, V_, 13, 5, 0);
					if (K_T)
						PartoPar_Temp.store(this, 2, &T, V_, 13, 5, 0);*/
					P = &CD2;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 13, 5);
					P->Init(6);
					return;
				}
			}
		}
	}
	else if (this == &CD3)
	{
		Ion_factor = Ion_.begin()->cs(XY_, Zone_);
		CX_factor = CX_.begin()->cs(XY_, Zone_);
		if (Zone_ == 1)
		{
			Diss1_factor = Diss1_[0].Cor_cs();
			Diss2_factor = Diss2_[0].Cor_cs();
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].Cor_cs();
		}
		else if (Zone_ == 6)
		{
			Diss1_factor = 0;
			Diss2_factor = 0;
			for (int i = 0; i < 3; i++)
				DS_factor[i] = 0;
		}
		else
		{
			Diss1_factor = Diss1_[0].cs(XY_[0], XY_[1]);
			Diss2_factor = Diss2_[0].cs(XY_[0], XY_[1]);
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].cs(XY_[0], XY_[1]);
		}
		if (Charge_ == 0)
		{
			double Sum_factor[4] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 4;
			Sum_factor[0] = Ion_factor;
			Sum_factor[1] = Sum_factor[0] + CX_factor;
			Sum_factor[2] = Sum_factor[1] + Diss1_factor;
			Sum_factor[3] = Sum_factor[2] + Diss2_factor;
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					Ion_.begin()->n_Add(XY_, collisionStatWeight());
					Charge_ = 1;
					setfate(0, 5, 6);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					CX_.begin()->n_Add(XY_, collisionStatWeight());
					Init(2, 1);
					Charge_ = 1;
					VtoVcharge();
					setfate(0, 1, 6);
					CalTn();
					PartoPar_Temp.store(this, 1, &D, V_2, 1, 6, 0);
					/*
					if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_2, 1, 6, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_2, 1, 6, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_2, 1, 6, 0);*/
					return;
				}
				else if (rand_one <
						 Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss1_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 7, 6, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 7, 6, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 7, 6, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 7, 6, 0);*/
					P = &CD2;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 7, 6);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss2_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 8, 6, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 8, 6, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 8, 6, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 8, 6, 0);*/
					P = &CD2;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 8, 6);
					P->Init(6);
					return;
				}
			}
		}
		else if (Charge_ == 1)
		{
			double Sum_factor[3] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 3;
			Sum_factor[0] = DS_factor[0];
			Sum_factor[1] = DS_factor[1] + Sum_factor[0];
			Sum_factor[2] = DS_factor[2] + Sum_factor[1];
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][0].n_Add(XY_, collisionStatWeight());
					P = &CD2;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 10, 6);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][1].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 11, 6, 0);
					/*
					if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 11, 6, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 11, 6, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 11, 6, 0);*/
					P = &CD2;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 11, 6);
					P->Init(6);
					return;
				}
				else if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][2].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 12, 6, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 12, 6, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 12, 6, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 12, 6, 0);*/
					P = &CD2;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 12, 6);
					P->Init(6);
					return;
				}
			}
		}
	}
	else if (this == &CD2)
	{
		Ion_factor = Ion_.begin()->cs(XY_, Zone_);
		CX_factor = CX_.begin()->cs(XY_, Zone_);
		if (Zone_ == 1)
		{
			Diss1_factor = Diss1_[0].Cor_cs();
			Diss2_factor = Diss2_[0].Cor_cs();
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].Cor_cs();
		}
		else if (Zone_ == 6)
		{
			Diss1_factor = 0;
			Diss2_factor = 0;
			for (int i = 0; i < 3; i++)
				DS_factor[i] = 0;
		}
		else
		{
			Diss1_factor = Diss1_[0].cs(XY_[0], XY_[1]);
			Diss2_factor = Diss2_[0].cs(XY_[0], XY_[1]);
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].cs(XY_[0], XY_[1]);
		}
		if (Charge_ == 0)
		{
			double Sum_factor[4] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 4;
			Sum_factor[0] = Ion_factor;
			Sum_factor[1] = Sum_factor[0] + CX_factor;
			Sum_factor[2] = Sum_factor[1] + Diss1_factor;
			Sum_factor[3] = Sum_factor[2] + Diss2_factor;
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					Ion_.begin()->n_Add(XY_, collisionStatWeight());
					Charge_ = 1;
					setfate(0, 5, 7);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					CX_.begin()->n_Add(XY_, collisionStatWeight());
					Init(2, 1);
					Charge_ = 1;
					VtoVcharge();
					setfate(0, 1, 7);
					CalTn();
					PartoPar_Temp.store(this, 1, &D, V_2, 1, 7, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_2, 1, 7, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_2, 1, 7, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_2, 1, 7, 0);*/
					return;
				}
				else if (rand_one <
						 Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss1_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 7, 7, 0);
					/*
					if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 7, 7, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 7, 7, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 7, 7, 0);*/
					P = &CD1;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 7, 7);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss2_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 8, 7, 0);
					/*
					if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 8, 7, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 8, 7, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 8, 7, 0);*/
					P = &CD1;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 8, 7);
					P->Init(6);
					return;
				}
			}
		}
		else if (Charge_ == 1)
		{
			double Sum_factor[3] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 3;
			Sum_factor[0] = DS_factor[0];
			Sum_factor[1] = DS_factor[1] + Sum_factor[0];
			Sum_factor[2] = DS_factor[2] + Sum_factor[1];
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][0].n_Add(XY_, collisionStatWeight());
					P = &CD1;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 10, 7);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][1].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 11, 7, 0);
					/*
					if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 11, 7, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 11, 7, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 11, 7, 0);*/
					P = &CD1;
					P->Particlefrom(this, 1, 1);
					P->setfate(0, 11, 7);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][2].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 12, 7, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 12, 7, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 12, 7, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 12, 7, 0);*/
					P = &CD1;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 12, 7);
					P->Init(6);
					return;
				}
			}
		}
	}
	else if (this == &CD1)
	{
		Ion_factor = Ion_.begin()->cs(XY_, Zone_);
		CX_factor = CX_.begin()->cs(XY_, Zone_);
		if (Zone_ == 1)
		{
			Diss1_factor = Diss1_[0].Cor_cs();
			Diss2_factor = Diss2_[0].Cor_cs();
			Diss3_factor = Diss3_[0].Cor_cs();
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].Cor_cs();
		}
		else if (Zone_ == 6)
		{
			Diss1_factor = 0;
			Diss2_factor = 0;
			Diss3_factor = 0;
			for (int i = 0; i < 3; i++)
				DS_factor[i] = 0;
		}
		else
		{
			Diss1_factor = Diss1_[0].cs(XY_[0], XY_[1]);
			Diss2_factor = Diss2_[0].cs(XY_[0], XY_[1]);
			Diss3_factor = Diss3_[0].cs(XY_[0], XY_[1]);
			for (int i = 0; i < 3; i++)
				DS_factor[i] = DS_[1][i].cs(XY_[0], XY_[1]);
		}
		if (Charge_ == 0)
		{
			double Sum_factor[5] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 5;
			Sum_factor[0] = Ion_factor;
			Sum_factor[1] = Sum_factor[0] + CX_factor;
			Sum_factor[2] = Sum_factor[1] + Diss1_factor;
			Sum_factor[3] = Sum_factor[2] + Diss2_factor;
			Sum_factor[4] = Sum_factor[3] + Diss3_factor;
			if (Tools::Random() < CollProb())
			{
				if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
				{
					Ion_.begin()->n_Add(XY_, collisionStatWeight());
					Charge_ = 1;
					setfate(0, 5, 8);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					CX_.begin()->n_Add(XY_, collisionStatWeight());
					Init(2, 1);
					Charge_ = 1;
					VtoVcharge();
					setfate(0, 1, 8);
					CalTn();
					PartoPar_Temp.store(this, 1, &D, V_2, 1, 8, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_2, 1, 8, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_2, 1, 8, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_2, 1, 8, 0);*/
					return;
				}
				else if (rand_one <
						 Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss1_[0].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 7, 8, 0);
					/*if (K_back == 1)
						PartoPar_Temp.store(this, 1, &H, V_, 7, 8, 0);
					if (K_back == 2)
						PartoPar_Temp.store(this, 1, &D, V_, 7, 8, 0);
					if (K_back == 3)
						PartoPar_Temp.store(this, 1, &T, V_, 7, 8, 0);*/
					P = &C;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 7, 8);
					P->Init(6);
					return;
				}
				else if (rand_one < Sum_factor[3] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss2_[0].n_Add(XY_, collisionStatWeight());
					P = &D;
					/*if (K_back == 1)
						P = &H;
					if (K_back == 2)
						P = &D;
					if (K_back == 3)
						P = &T;*/
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 14, 8);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[4] / Sum_factor[Num_Collision_D2 - 1])
				{
					Diss3_[0].n_Add(XY_, collisionStatWeight());
					P = &C;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 8, 8);
					P->Init(6);
					return;
				}
			}
		}
		else if (Charge_ == 1)
		{
			double Sum_factor[3] = {0.}, rand_one = Tools::Random();
			int Num_Collision_D2 = 3;
			Sum_factor[0] = DS_factor[0];
			Sum_factor[1] = DS_factor[1] + Sum_factor[0];
			Sum_factor[2] = DS_factor[2] + Sum_factor[1];
			if (Tools::Random() < CollProb())
			{
				if (rand_one < CollProb())
				{
					DS_[1][0].n_Add(XY_, collisionStatWeight());
					P = &C;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 10, 8);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][1].n_Add(XY_, collisionStatWeight());
					P = &D;
					/*if (K_back == 1)
						P = &H;
					if (K_back == 2)
						P = &D;
					if (K_back == 3)
						P = &T;*/
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 11, 8);
					P->Init(6);
					return;
				}
				else if (rand_one <
						 Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
				{
					DS_[1][2].n_Add(XY_, collisionStatWeight());
					PartoPar_Temp.store(this, 1, &D, V_, 12, 8, 0);
					P = &C;
					P->Particlefrom(this, 1, 0);
					P->setfate(0, 12, 8);
					P->Init(6);
					return;
				}
			}
		}
	}
	else
	{
		if (Charge_ == MaxCharge_)
		{
			Ion_factor = 0;
			CX_factor = 0;
			Rec_factor = Rec_[Charge_ - 1].cs(XY_, Zone_);
		}
		else if (Charge_ == 0)
		{
			Ion_factor = Ion_[Charge_].cs(XY_, Zone_);
			CX_factor = CX_[Charge_].cs(XY_, Zone_);
			Rec_factor = 0;
		}
		else
		{
			Ion_factor = Ion_[Charge_].cs(XY_, Zone_);
			CX_factor = CX_[Charge_].cs(XY_, Zone_);
			Rec_factor = Rec_[Charge_ - 1].cs(XY_, Zone_);
		}
		double Sum_factor[3] = {0.}, rand_one = Tools::Random();
		int Num_Collision_D2 = 3;
		Sum_factor[0] = Ion_factor;
		Sum_factor[1] = Sum_factor[0] + CX_factor;
		Sum_factor[2] = Sum_factor[1] + Rec_factor;
		if (Tools::Random() < CollProb())
		{
			if (rand_one < Sum_factor[0] / Sum_factor[Num_Collision_D2 - 1])
			{
				Ion_[Charge_].n_Add(XY_, collisionStatWeight());
				Charge_ += 1;
				setfate(0, 7, Index_);
				return;
			}
			else if (rand_one < Sum_factor[1] / Sum_factor[Num_Collision_D2 - 1])
			{
				CX_[Charge_].n_Add(XY_, collisionStatWeight());
				Init(2, 1);
				Charge_ += 1;
				setfate(0, 1, Index_);
				CalTn();
				PartoPar_Temp.store(this, 1, &D, V_2, 1, Index_, 0);
				/*if (K_back == 1)
					PartoPar_Temp.store(this, 1, &H, V_2, 1, Index_, 0);
				if (K_back == 2)
					PartoPar_Temp.store(this, 1, &D, V_2, 1, Index_, 0);
				if (K_back == 3)
					PartoPar_Temp.store(this, 1, &T, V_2, 1, Index_, 0);*/
				return;
			}
			else if (rand_one < Sum_factor[2] / Sum_factor[Num_Collision_D2 - 1])
			{
				Rec_[Charge_].n_Add(XY_, collisionStatWeight());
				Charge_ -= 1;
				setfate(0, 4, Index_);
				return;
			}
		}
	}
}

int Particle::H2PCollCal(double *neutral_energy_eV)
{
	// D2+ from ionization or CX of D2 is not followed (input.dat 4c, NFOLI = -1): it reacts at once, with
	// the molecule's velocity V_, in AMJUEL H.4 2.2.11, 2.2.12 or 2.2.14 (MolecularCard). E0 of the D2+
	// is shared among the products by mass, EHEAVY by inverse mass. *neutral_energy_eV is the
	// centre-of-mass energy of each neutral product (EHEAVY / 2).
	if (neutral_energy_eV != nullptr)
		*neutral_energy_eV = 0.0;
	double Sum_factor[3] = {0.}, rand_one = Tools::Random();
	Sum_factor[0] = DS_factor[0];
	Sum_factor[1] = Sum_factor[0] + DS_factor[1];
	Sum_factor[2] = Sum_factor[1] + DS_factor[2];
	if (!(Sum_factor[2] > 0.0))
		return -1;
	const double V_temp2 = Zone_ < 6 ? B[XY_[0]][XY_[1]][0] * V_[0] + B[XY_[0]][XY_[1]][1] * V_[1] + B[XY_[0]][XY_[1]][2] * V_[2] : 0.;
	const double e0 = 0.5 * mass_ * (V_[0] * V_[0] + V_[1] * V_[1] + V_[2] * V_[2]);
	auto count = [this](ParCollCar &channel)
	{
		channel.n_Add(XY_, collisionStatWeight());
		if (MeshMode == 3)
			channel.n_Add(Tri_Index_, collisionStatWeight());
	};

	if (rand_one < Sum_factor[0] / Sum_factor[2])
	{
		// 2.2.11 e + D2+ -> 2 D+ + 2e
		count(DS_[1][0]);
		if (K_mu == 1)
		{
			if (this == &D2)
			{
				DS_[1][0].Mu_Add(XY_, 2. * Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
				DS_[1][0].E_Add(XY_, 2. * (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
			}
			if (this == &T2)
			{
				DS_[1][0].Mu_Add(XY_, 2. * Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
				DS_[1][0].E_Add(XY_, 2. * (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * Tools::sqr(ua_D_1[XY_[0]][XY_[1]])) * collisionStatWeight());
			}
		}
		else
			scorePlasmaSource(DS_[1][0], mass_ * V_temp2, e0 + MolecularCard::DS1EHeavy * qe, MolecularCard::DS1EElec * qe);
		return 0;
	}
	if (rand_one < Sum_factor[1] / Sum_factor[2])
	{
		// 2.2.12 e + D2+ -> D + D+ + e
		if (neutral_energy_eV != nullptr)
			*neutral_energy_eV = 0.5 * MolecularCard::DS2EHeavy;
		count(DS_[1][1]);
		if (K_mu == 1)
		{
			if (this == &D2)
			{
				DS_[1][1].Mu_Add(XY_, Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
				DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_D_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
			}
			if (this == &T2)
			{
				DS_[1][1].Mu_Add(XY_, Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
				DS_[1][1].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_T_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
			}
		}
		else
			scorePlasmaSource(DS_[1][1], 0.5 * mass_ * V_temp2, 0.5 * e0 + 0.5 * MolecularCard::DS2EHeavy * qe,
							  MolecularCard::DS2EElec * qe);
		return 1;
	}
	// 2.2.14 e + D2+ -> 2 D: the electron energy <sigma v E>_H.8 / <sigma v>_H.4 goes to the atoms
	const double dr_heavy_eV = drHeavyEnergyEV(DS_factor[2]);
	if (neutral_energy_eV != nullptr)
		*neutral_energy_eV = 0.5 * dr_heavy_eV;
	count(DS_[1][2]);
	if (K_mu == 1)
	{
		if (this == &D2)
		{
			DS_[1][2].Mu_Add(XY_, Dmass * ua_D_1[XY_[0]][XY_[1]] * collisionStatWeight());
			DS_[1][2].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_D_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
		}
		if (this == &T2)
		{
			DS_[1][2].Mu_Add(XY_, Tmass * ua_T_1[XY_[0]][XY_[1]] * collisionStatWeight());
			DS_[1][2].E_Add(XY_, (3. / 2 * Tn_ * qe + 1. / 2 * Dmass * (Tools::sqr(ua_T_1[XY_[0]][XY_[1]]))) * collisionStatWeight());
		}
	}
	else
		scorePlasmaSource(DS_[1][2], 0., 0., -dr_heavy_eV * qe);
	return 2;
}

void Particle::Pump_add(int i, double Sum)
{
	Pump_[i] += Sum;
}

double Particle::Pump(int i)
{
	return Pump_[i];
}

void Particle::Stat(int n)
{
	for (int i = 0; i < N_poloidal; i++)
		for (int j = 0; j < N_radial; j++)
		{
			if (this == &H || this == &D || this == &T)
			{
				if (Sum_n_[i][j][0] != 0)
				{
					for (int m = 0; m < 3; m++)
					{
						V_Grid_[i][j][m][0] = Sum_V_[i][j][m][0] / Sum_n_[i][j][0];
						V_Grid_CX_Ion_Af_[i][j][m][0] = Sum_V_CX_Ion_Af_[i][j][m][0] / Sum_n_[i][j][0];
						V_Grid_CX_Ion_Be_[i][j][m][0] = Sum_V_CX_Ion_Be_[i][j][m][0] / Sum_n_[i][j][0];
						V_Grid_CX_Neu_Af_[i][j][m][0] = Sum_V_CX_Neu_Af_[i][j][m][0] / Sum_n_[i][j][0];
						V_Grid_CX_Neu_Be_[i][j][m][0] = Sum_V_CX_Neu_Be_[i][j][m][0] / Sum_n_[i][j][0];
						V_D_1_[i][j][m][0] = Sum_V_D_1_[i][j][m][0] / Num_V_D_1_[i][j][0];
					}
					E_[i][j][0] = Sum_E_[i][j][0] / Sum_n_[i][j][0];
					// EIRENE tDatom/tDmolecule includes directed kinetic energy.
					T_[i][j][0] = 2. / 3. * E_[i][j][0];
				}
				n_[i][j][0] = Sum_n_[i][j][0] / Volume[i][j];
				for (int m = 0; m < 4; m++)
					if (n_Flux_Grid_[fluxGridIndex(i, j, m)] != 0)
						T_Flux_Grid_[fluxGridIndex(i, j, m)] /= n_Flux_Grid_[fluxGridIndex(i, j, m)];
				// FT_.normalizeByVolume();
			}
			else
				for (int k = 0; k <= MaxCharge_; k++)
				{
					if (Sum_n_[i][j][k] != 0)
					{
						for (int m = 0; m < 3; m++)
						{
							V_Grid_[i][j][m][k] = Sum_V_[i][j][m][k] / Sum_n_[i][j][k];
						}
						E_[i][j][k] = Sum_E_[i][j][k] / Sum_n_[i][j][k];
						T_[i][j][k] = 2. / 3. * E_[i][j][k];
					}
					n_[i][j][k] = Sum_n_[i][j][k] / Volume[i][j];
					for (int m = 0; m < Num_array_ + 1; m++)
					{
						Sum_n_array_[i][j][k][m] /= Volume[i][j];
					}
				}
		}
	for (int k = 0; k <= MaxCharge_; k++)
	{
		if (this == &H || this == &D || this == &T)
		{
			if (k != MaxCharge_)
			{
				if (this == &D)
				{
					CX_[k].Stat(k, n_, &PRC96_D, n_D_1);
					CX_[k].Stat1(k, n_, &PRC96_D, n_D_1);
					if (K_DT)
						CX_DT_[k].Stat(k, n_, &PRC96_D, n_T_1);
				}
				else if (this == &T)
				{
					CX_[k].Stat(k, n_, &PRC96_D, n_T_1);
					CX_[k].Stat1(k, n_, &PRC96_D, n_T_1);
					if (K_DT)
						CX_DT_[k].Stat(k, n_, &PRC96_D, n_D_1);
				}
				if (K_database_Pra == 1)
				{
					Ion_[k].Stat(k, n_, &PLT12_H);
				}
				else
				{
					Ion_[k].StatEIRENE(k, n_, &R2_1_5_H10, 13.6);
				}
				R_with_H_[0].Stat(k, n_, NULL);
			}
			if (k != 0)
			{
				for (int m = 0; m < N_poloidal; m++)
					for (int n = 0; n < N_radial; n++)
					{
						if (this == &D)
							n_[m][n][k] = n_D_1[m][n];
						else if (this == &T)
							n_[m][n][k] = n_T_1[m][n];
					}
				Rec_[k].RecStat(k, n_, &PRB12_H);
			}
		}
		if (this == &H2 || this == &D2 || this == &T2)
		{
			if (k == 0)
			{
				Ion_[k].Stat(0, n_, NULL);
				CX_[k].Stat(0, n_, NULL);
				Ela_[k].Stat(0, n_, NULL);
				MAR_[k].Stat(0, n_, NULL);
				Diss1_[k].Stat(0, n_, NULL);
				Diss2_[k].Stat(0, n_, NULL);
			}
			else if (k == 1)
			{
				for (int i = 0; i < 3; i++)
				{
					DS_[1][i].Stat(0, n_, NULL);
				}
				for (int a = RealCellBeginI(); a < RealCellEndI(); a++)
				{
					for (int b = RealCellBeginJ(); b < RealCellEndJ(); b++)
					{
						const double loss_rate = R2_2_11_H4.cal(ne[a][b], Te[a][b]) + R2_2_12_H4.cal(ne[a][b], Te[a][b]) + R2_2_14_H4.cal(ne[a][b], Te[a][b]);
						double production_rate = Ion_[0].Sn(a, b) + CX_[0].Sn(a, b);
						if (K_DT && K_CX_DT)
							production_rate += CX_DT_[0].Sn(a, b);
						// Molecular-ion density is closed by local steady-state balance.
						// Collision counters are cell-integrated rates, so divide by cell volume to get volumetric production.
						if (ne[a][b] > 0. && loss_rate > 0. && Volume[a][b] > 0.)
							n_[a][b][1] = (production_rate / Volume[a][b]) / (ne[a][b] * loss_rate);
						else
							n_[a][b][1] = 0.;
						double Var_temp = R2_2_14_H2.cal(ne[a][b], Te[a][b]);
						DS_[1][2].SetPra(a, b, ne[a][b] * n_[a][b][1] * R2_2_14_H8.cal(ne[a][b], Te[a][b], &Var_temp));
					}
				}
			}
		}
		if (this == &C)
		{
			if (k != MaxCharge_)
			{
				Ion_[k].Stat(k, n_, &PLT96_C);
				CX_[k].Stat(k, n_, &PRC96_C);
			}
			if (k != 0)
				Rec_[k].RecStat(k, n_, &PRB96_C);
		}
		if (this == &Ar)
		{
			if (k != MaxCharge_)
			{
				Ion_[k].Stat(k, n_, &PLT89_Ar);
				CX_[k].Stat(k, n_, &PRC89_Ar);
			}
			if (k != 0)
				Rec_[k].RecStat(k, n_, &PRB89_Ar);
		}
		if (this == &CD4)
		{
			if (k == 0)
			{
				Ion_[k].Stat(k, n_, NULL);
				CX_[k].Stat(k, n_, NULL);
				Diss1_[k].Stat(0, n_, NULL);
				Diss2_[k].Stat(0, n_, NULL);
			}
			else if (Charge_ == 1)
			{
				for (int m = 0; m < 4; m++)
					DS_[k][m].Stat(0, n_, NULL);
			}
		}
		if (this == &CD3)
		{
			if (k == 0)
			{
				Ion_.begin()->Stat(k, n_, NULL);
				CX_.begin()->Stat(k, n_, NULL);
				Diss1_[k].Stat(0, n_, NULL);
				Diss2_[k].Stat(0, n_, NULL);
			}
			else if (Charge_ == 1)
			{
				for (int m = 0; m < 3; m++)
					DS_[k][m].Stat(0, n_, NULL);
			}
		}
		if (this == &CD2)
		{
			if (k == 0)
			{
				Ion_.begin()->Stat(k, n_, NULL);
				CX_.begin()->Stat(k, n_, NULL);
				Diss1_[k].Stat(0, n_, NULL);
				Diss2_[k].Stat(0, n_, NULL);
			}
			else if (Charge_ == 1)
			{
				for (int m = 0; m < 3; m++)
					DS_[k][m].Stat(0, n_, NULL);
			}
		}
		if (this == &CD1)
		{
			if (k == 0)
			{
				Ion_.begin()->Stat(k, n_, NULL);
				CX_.begin()->Stat(k, n_, NULL);
				Diss1_[k].Stat(0, n_, NULL);
				Diss2_[k].Stat(0, n_, NULL);
				Diss3_[k].Stat(0, n_, NULL);
			}
			else if (Charge_ == 1)
			{
				for (int m = 0; m < 3; m++)
					DS_[k][m].Stat(0, n_, NULL);
			}
		}
	}
	for (int i = 0; i < CXtoWall_.size(); i++)
	{
		CXtoWall_.at(i).stat();
	}
	for (int i = 0; i < RectoWall_.size(); i++)
	{
		RectoWall_.at(i).stat();
	}
	for (int i = 0; i < AlltoWall_.size(); i++)
	{
		AlltoWall_.at(i).stat();
	}

	for (int i = 0; i < CXtoTarget_.size(); i++)
	{
		CXtoTarget_.at(i).stat();
	}
	for (int i = 0; i < RectoTarget_.size(); i++)
	{
		RectoTarget_.at(i).stat();
	}
	for (int i = 0; i < AlltoTarget_.size(); i++)
	{
		AlltoTarget_.at(i).stat();
	}

	for (int i = 0; i < CXtoPlasmaBoundary_.size(); i++)
	{
		CXtoPlasmaBoundary_.at(i).stat();
	}
	for (int i = 0; i < RectoPlasmaBoundary_.size(); i++)
	{
		RectoPlasmaBoundary_.at(i).stat();
	}
	for (int i = 0; i < AlltoPlasmaBoundary_.size(); i++)
	{
		AlltoPlasmaBoundary_.at(i).stat();
	}
	/*for (int j = 0; j < 2; j++)
	{
		for (int i = 0; i < num_GridBoundry; i++)
			EneFlux_GridBoundry[i][j] /= Flux_GridBoundry[i][j];

		for (int i = 0; i < num_PFRBoundry; i++)
			EneFlux_PFRBoundry[i][j] /= Flux_PFRBoundry[i][j];

		for (int i = 0; i < num_CoreBoundry; i++)
			EneFlux_CoreBoundry[i][j] /= Flux_CoreBoundry[i][j];

		for (int i = 0; i < radialLastIndex(); i++)
		{
			EneFlux_Target_l[i][j] /= Flux_Target_l[i][j];
			EneFlux_Target_r[i][j] /= Flux_Target_r[i][j];
		}
	}*/
}

void Particle::Stat_Tri(int n)
{
	double a, b;
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		a = Tri_B2_[i][0];
		b = Tri_B2_[i][1];
		if (this == &H || this == &D || this == &T)
		{
			if (Tri_Sum_n_[i][0] != 0)
			{
				for (int m = 0; m < 3; m++)
				{
					Tri_V_Grid_[i][m][0] = Tri_Sum_V_[i][m][0] / Tri_Sum_n_[i][0];
				}
				Tri_E_[i][0] = Tri_Sum_E_[i][0] / Tri_Sum_n_[i][0];
				Tri_T_[i][0] = 2. / 3. * Tri_E_[i][0];
			}
			Tri_n_[i][0] = Tri_Sum_n_[i][0] / Grid4.triVolume(i);
		}
		else
		{
			for (int k = 0; k < MaxCharge_; k++)
			{
				if (Tri_Sum_n_[i][k] != 0)
				{
					for (int m = 0; m < 3; m++)
					{
						Tri_V_Grid_[i][m][k] = Tri_Sum_V_[i][m][k] / Tri_Sum_n_[i][k];
					}
					Tri_E_[i][k] = Tri_Sum_E_[i][k] / Tri_Sum_n_[i][k];
					Tri_T_[i][k] = 2. / 3. * Tri_E_[i][k];
				}
				Tri_n_[i][k] = Tri_Sum_n_[i][k] / Grid4.triVolume(i);
			}
		}
	}
	if (this == &H || this == &D || this == &T)
	{
		if (this == &D)
		{
			CX_[0].Stat_Tri(0, Tri_n_, &PRC96_D, n_D_1);
			if (K_DT)
			{
				CX_DT_[0].Stat_Tri(0, Tri_n_, &PRC96_D, n_T_1);
			}
		}
		else if (this == &T)
		{
			CX_[0].Stat_Tri(0, Tri_n_, &PRC96_D, n_T_1);
			if (K_DT)
			{
				CX_DT_[0].Stat_Tri(0, Tri_n_, &PRC96_D, n_D_1);
			}
		}
		if (K_database_Pra == 1)
		{
			Ion_[0].Stat_Tri(0, Tri_n_, &PLT12_H);
		}
		else
		{
			Ion_[0].StatEIRENE_Tri(0, Tri_n_, &R2_1_5_H10, 13.6);
		}

		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			if (Grid4.if_in_plasmagrid(i))
			{
				if (this == &D)
				{
					Tri_n_[i][1] = n_D_1[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)];
				}
				else if (this == &T)
				{
					Tri_n_[i][1] = n_T_1[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)];
				}
			}
		}
		Rec_[1].RecStat_Tri(1, Tri_n_, &PRB12_H);
		R_with_H_[0].Stat_Tri(0, Tri_n_, NULL);
		R_with_H2_[0].Stat_Tri(0, Tri_n_, NULL);
	}
	if (this == &H2 || this == &D2 || this == &T2)
	{
		Ion_[0].Stat_Tri(0, Tri_n_, NULL);
		CX_[0].Stat_Tri(0, Tri_n_, NULL);
		if (K_DT && K_CX_DT)
		{
			CX_DT_[0].Stat_Tri(0, Tri_n_, NULL);
		}
		Ela_[0].Stat_Tri(0, Tri_n_, NULL);
		MAR_[0].Stat_Tri(0, Tri_n_, NULL);
		Diss1_[0].Stat_Tri(0, Tri_n_, NULL);
		Diss2_[0].Stat_Tri(0, Tri_n_, NULL);
		R_with_H_[0].Stat_Tri(0, Tri_n_, NULL);
		R_with_H2_[0].Stat_Tri(0, Tri_n_, NULL);
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			if (Grid4.if_in_plasmagrid(i))
			{
				const int a = Grid4.b2_index(i, 0);
				const int b = Grid4.b2_index(i, 1);
				const double loss_rate = R2_2_11_H4.cal(ne[a][b], Te[a][b]) + R2_2_12_H4.cal(ne[a][b], Te[a][b]) + R2_2_14_H4.cal(ne[a][b], Te[a][b]);
				double production_rate = Ion_[0].Sn(i) + CX_[0].Sn(i);
				if (K_DT && K_CX_DT)
				{
					production_rate += CX_DT_[0].Sn(i);
				}
				const double volume = Grid4.triVolume(i);
				if (ne[a][b] > 0. && loss_rate > 0. && volume > 0.)
				{
					Tri_n_[i][1] = (production_rate / volume) / (ne[a][b] * loss_rate);
				}
				else
				{
					Tri_n_[i][1] = 0.;
				}
			}
			else
			{
				Tri_n_[i][1] = 0.;
			}
		}
		for (int i = 0; i < 3; i++)
		{
			DS_[1][i].Stat_Tri(1, Tri_n_, NULL);
		}
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			if (Grid4.if_in_plasmagrid(i))
			{
				const int a = Grid4.b2_index(i, 0);
				const int b = Grid4.b2_index(i, 1);
				double Var_temp = R2_2_14_H2.cal(ne[a][b], Te[a][b]);
				DS_[1][2].SetPra_Tri(i, ne[a][b] * Tri_n_[i][1] * R2_2_14_H8.cal(ne[a][b], Te[a][b], &Var_temp));
			}
		}
	}
}

void Particle::DumpD2pBalance_B2()
{
	if (this != &D2)
		return;

	ofstream out(Outputpath + "D2p_balance_B2.csv");
	out << std::setprecision(17);
	out << "i,j,Volume_m3,ne_m3,Te_eV,"
		   "P_Ion_D2_s-1,P_CX_D2_s-1,P_CXDT_D2_s-1,P_total_s-1,"
		   "k_2p2p11_H4_m3s,k_2p2p12_H4_m3s,k_2p2p14_H4_m3s,k_loss_total_m3s,"
		   "frac_2p2p11_H4,frac_2p2p12_H4,frac_2p2p14_H4,"
		   "nu_loss_s-1,n_D2p_m-3,L_2p2p11_H4_s-1,L_2p2p12_H4_s-1,L_2p2p14_H4_s-1,"
		   "L_total_s-1,closure_relerr\n";

	for (int i = RealCellBeginI(); i < RealCellEndI(); ++i)
	{
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); ++j)
		{
			const double volume = Volume[i][j];
			const double electron_density = ne[i][j];
			const double electron_temperature = Te[i][j];
			const double p_ion = Ion_[0].Sn(i, j);
			const double p_cx = CX_[0].Sn(i, j);
			const double p_cxdt = (K_DT && K_CX_DT) ? CX_DT_[0].Sn(i, j) : 0.0;
			const double p_total = p_ion + p_cx + p_cxdt;
			const double k_ds1 = R2_2_11_H4.cal(electron_density, electron_temperature);
			const double k_ds2 = R2_2_12_H4.cal(electron_density, electron_temperature);
			const double k_ds3 = R2_2_14_H4.cal(electron_density, electron_temperature);
			const double k_loss = k_ds1 + k_ds2 + k_ds3;
			const double frac_ds1 = k_loss > 0.0 ? k_ds1 / k_loss : 0.0;
			const double frac_ds2 = k_loss > 0.0 ? k_ds2 / k_loss : 0.0;
			const double frac_ds3 = k_loss > 0.0 ? k_ds3 / k_loss : 0.0;
			const double nu_loss = electron_density > 0.0 ? electron_density * k_loss : 0.0;
			const bool valid = electron_density > 0.0 && volume > 0.0 && k_loss > 0.0;
			const double density = valid ? n_[i][j][1] : 0.0;
			const double l_ds1 = valid ? electron_density * density * k_ds1 * volume : 0.0;
			const double l_ds2 = valid ? electron_density * density * k_ds2 * volume : 0.0;
			const double l_ds3 = valid ? electron_density * density * k_ds3 * volume : 0.0;
			const double l_total = l_ds1 + l_ds2 + l_ds3;
			const double closure = valid
									   ? (l_total - p_total) / std::max(std::abs(p_total), 1e-300)
									   : 0.0;

			out << i << ',' << j << ',' << volume << ',' << electron_density << ','
				<< electron_temperature << ',' << p_ion << ',' << p_cx << ',' << p_cxdt << ','
				<< p_total << ',' << k_ds1 << ',' << k_ds2 << ',' << k_ds3 << ',' << k_loss << ','
				<< frac_ds1 << ',' << frac_ds2 << ',' << frac_ds3 << ','
				<< nu_loss << ',' << density << ',' << l_ds1 << ',' << l_ds2 << ',' << l_ds3 << ','
				<< l_total << ',' << closure << '\n';
		}
	}
}

void Particle::DumpD2pBalance_Tri()
{
	if (this != &D2 || MeshMode != 3)
		return;

	ofstream out(Outputpath + "D2p_balance_Tri.csv");
	out << std::setprecision(17);
	out << "tri,b2_i,b2_j,triVolume_m3,ne_m3,Te_eV,"
		   "P_Ion_D2_s-1,P_CX_D2_s-1,P_CXDT_D2_s-1,P_total_s-1,"
		   "k_2p2p11_H4_m3s,k_2p2p12_H4_m3s,k_2p2p14_H4_m3s,k_loss_total_m3s,"
		   "frac_2p2p11_H4,frac_2p2p12_H4,frac_2p2p14_H4,"
		   "nu_loss_s-1,n_D2p_m-3,L_2p2p11_H4_s-1,L_2p2p12_H4_s-1,L_2p2p14_H4_s-1,"
		   "L_total_s-1,closure_relerr\n";

	for (int tri = 0; tri < Grid4.num_tris(); ++tri)
	{
		if (!Grid4.if_in_plasmagrid(tri))
			continue;
		const int i = Grid4.b2_index(tri, 0);
		const int j = Grid4.b2_index(tri, 1);
		const double volume = Grid4.triVolume(tri);
		const double electron_density = ne[i][j];
		const double electron_temperature = Te[i][j];
		const double p_ion = Ion_[0].Sn(tri);
		const double p_cx = CX_[0].Sn(tri);
		const double p_cxdt = (K_DT && K_CX_DT) ? CX_DT_[0].Sn(tri) : 0.0;
		const double p_total = p_ion + p_cx + p_cxdt;
		const double k_ds1 = R2_2_11_H4.cal(electron_density, electron_temperature);
		const double k_ds2 = R2_2_12_H4.cal(electron_density, electron_temperature);
		const double k_ds3 = R2_2_14_H4.cal(electron_density, electron_temperature);
		const double k_loss = k_ds1 + k_ds2 + k_ds3;
		const double frac_ds1 = k_loss > 0.0 ? k_ds1 / k_loss : 0.0;
		const double frac_ds2 = k_loss > 0.0 ? k_ds2 / k_loss : 0.0;
		const double frac_ds3 = k_loss > 0.0 ? k_ds3 / k_loss : 0.0;
		const double nu_loss = electron_density > 0.0 ? electron_density * k_loss : 0.0;
		const bool valid = electron_density > 0.0 && volume > 0.0 && k_loss > 0.0;
		const double density = valid ? Tri_n_[tri][1] : 0.0;
		const double l_ds1 = valid ? electron_density * density * k_ds1 * volume : 0.0;
		const double l_ds2 = valid ? electron_density * density * k_ds2 * volume : 0.0;
		const double l_ds3 = valid ? electron_density * density * k_ds3 * volume : 0.0;
		const double l_total = l_ds1 + l_ds2 + l_ds3;
		const double closure = valid
								   ? (l_total - p_total) / std::max(std::abs(p_total), 1e-300)
								   : 0.0;

		out << tri << ',' << i << ',' << j << ',' << volume << ',' << electron_density << ','
			<< electron_temperature << ',' << p_ion << ',' << p_cx << ',' << p_cxdt << ','
			<< p_total << ',' << k_ds1 << ',' << k_ds2 << ',' << k_ds3 << ',' << k_loss << ','
			<< frac_ds1 << ',' << frac_ds2 << ',' << frac_ds3 << ','
			<< nu_loss << ',' << density << ',' << l_ds1 << ',' << l_ds2 << ',' << l_ds3 << ','
			<< l_total << ',' << closure << '\n';
	}
}

void Particle::DumpD2pPhysicsDecomposition_B2()
{
	if (this != &D2)
		return;

	double sum_p_ion = 0.0;
	double sum_p_cx = 0.0;
	double sum_p_total = 0.0;
	double sum_l_ds1 = 0.0;
	double sum_l_ds2 = 0.0;
	double sum_l_ds3 = 0.0;
	double volume_integral_density = 0.0;
	double p_weighted_te_sum = 0.0;
	double p_weighted_ne_sum = 0.0;
	double p_weighted_tau_sum = 0.0;

	for (int i = RealCellBeginI(); i < RealCellEndI(); ++i)
	{
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); ++j)
		{
			const double volume = Volume[i][j];
			const double electron_density = ne[i][j];
			const double electron_temperature = Te[i][j];
			const double p_ion = Ion_[0].Sn(i, j);
			const double p_cx = CX_[0].Sn(i, j);
			const double p_total = p_ion + p_cx;
			const double k_ds1 = R2_2_11_H4.cal(electron_density, electron_temperature);
			const double k_ds2 = R2_2_12_H4.cal(electron_density, electron_temperature);
			const double k_ds3 = R2_2_14_H4.cal(electron_density, electron_temperature);
			const double k_loss = k_ds1 + k_ds2 + k_ds3;
			const double nu_loss = electron_density > 0.0 ? electron_density * k_loss : 0.0;
			const bool valid = electron_density > 0.0 && volume > 0.0 && k_loss > 0.0;
			const double density = valid ? n_[i][j][1] : 0.0;
			const double tau = nu_loss > 0.0 ? 1.0 / nu_loss : 0.0;

			sum_p_ion += p_ion;
			sum_p_cx += p_cx;
			sum_p_total += p_total;
			if (valid)
			{
				sum_l_ds1 += electron_density * density * k_ds1 * volume;
				sum_l_ds2 += electron_density * density * k_ds2 * volume;
				sum_l_ds3 += electron_density * density * k_ds3 * volume;
				volume_integral_density += density * volume;
			}
			p_weighted_te_sum += p_total * electron_temperature;
			p_weighted_ne_sum += p_total * electron_density;
			p_weighted_tau_sum += p_total * tau;
		}
	}

	ofstream out(Outputpath + "D2p_physics_decomposition_B2.csv");
	out << std::setprecision(17);
	out << "i,j,Volume_m3,ne_m3,Te_eV,n_D2_m-3,n_D2p_m-3,"
		   "P_Ion_D2_s-1,P_CX_D2_s-1,P_total_s-1,"
		   "k_2p2p11_H4_m3s,k_2p2p12_H4_m3s,k_2p2p14_H4_m3s,"
		   "L_2p2p11_H4_s-1,L_2p2p12_H4_s-1,L_2p2p14_H4_s-1,"
		   "frac_2p2p11_H4,frac_2p2p12_H4,frac_2p2p14_H4,nu_loss_s-1,tau_D2p_s,"
		   "source_weighted_Te_eV,source_weighted_ne_m-3\n";

	for (int i = RealCellBeginI(); i < RealCellEndI(); ++i)
	{
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); ++j)
		{
			const double volume = Volume[i][j];
			const double electron_density = ne[i][j];
			const double electron_temperature = Te[i][j];
			const double density_d2 = volume > 0.0 ? n_[i][j][0] : 0.0;
			const double p_ion = Ion_[0].Sn(i, j);
			const double p_cx = CX_[0].Sn(i, j);
			const double p_total = p_ion + p_cx;
			const double k_ds1 = R2_2_11_H4.cal(electron_density, electron_temperature);
			const double k_ds2 = R2_2_12_H4.cal(electron_density, electron_temperature);
			const double k_ds3 = R2_2_14_H4.cal(electron_density, electron_temperature);
			const double k_loss = k_ds1 + k_ds2 + k_ds3;
			const double frac_ds1 = k_loss > 0.0 ? k_ds1 / k_loss : 0.0;
			const double frac_ds2 = k_loss > 0.0 ? k_ds2 / k_loss : 0.0;
			const double frac_ds3 = k_loss > 0.0 ? k_ds3 / k_loss : 0.0;
			const double nu_loss = electron_density > 0.0 ? electron_density * k_loss : 0.0;
			const double tau = nu_loss > 0.0 ? 1.0 / nu_loss : 0.0;
			const bool valid = electron_density > 0.0 && volume > 0.0 && k_loss > 0.0;
			const double density_d2p = valid ? n_[i][j][1] : 0.0;
			const double l_ds1 = valid ? electron_density * density_d2p * k_ds1 * volume : 0.0;
			const double l_ds2 = valid ? electron_density * density_d2p * k_ds2 * volume : 0.0;
			const double l_ds3 = valid ? electron_density * density_d2p * k_ds3 * volume : 0.0;
			const double weighted_te =
				sum_p_total > 0.0 ? p_total * electron_temperature / sum_p_total : 0.0;
			const double weighted_ne =
				sum_p_total > 0.0 ? p_total * electron_density / sum_p_total : 0.0;

			out << i << ',' << j << ',' << volume << ',' << electron_density << ','
				<< electron_temperature << ',' << density_d2 << ',' << density_d2p << ','
				<< p_ion << ',' << p_cx << ',' << p_total << ',' << k_ds1 << ',' << k_ds2 << ','
				<< k_ds3 << ',' << l_ds1 << ',' << l_ds2 << ',' << l_ds3 << ','
				<< frac_ds1 << ',' << frac_ds2 << ',' << frac_ds3 << ','
				<< nu_loss << ',' << tau << ',' << weighted_te << ',' << weighted_ne << '\n';
		}
	}

	ofstream summary(Outputpath + "D2p_physics_decomposition_summary.csv");
	summary << std::setprecision(17);
	summary << "sum_P_Ion_D2_s-1,sum_P_CX_D2_s-1,sum_P_total_s-1,"
			   "sum_L_2p2p11_H4_s-1,sum_L_2p2p12_H4_s-1,sum_L_2p2p14_H4_s-1,"
			   "volume_integral_n_D2p,P_weighted_average_Te_eV,"
			   "P_weighted_average_ne_m-3,P_weighted_average_tau_D2p_s,"
			   "code_L_2p2p12_H4_s-1,code_frac_2p2p12_H4,"
			   "eirene_reaction13_L_s-1,ratio_code_to_eirene_reaction13,comparison_note\n";
	const double sum_l_total = sum_l_ds1 + sum_l_ds2 + sum_l_ds3;
	const double code_frac_2p2p12 = sum_l_total > 0.0 ? sum_l_ds2 / sum_l_total : 0.0;
	summary << sum_p_ion << ',' << sum_p_cx << ',' << sum_p_total << ','
			<< sum_l_ds1 << ',' << sum_l_ds2 << ',' << sum_l_ds3 << ','
			<< volume_integral_density << ','
			<< (sum_p_total > 0.0 ? p_weighted_te_sum / sum_p_total : 0.0) << ','
			<< (sum_p_total > 0.0 ? p_weighted_ne_sum / sum_p_total : 0.0) << ','
			<< (sum_p_total > 0.0 ? p_weighted_tau_sum / sum_p_total : 0.0) << ','
			<< sum_l_ds2 << ',' << code_frac_2p2p12 << ','
			<< 0.0 << ',' << 0.0 << ','
			<< "Need EIRENE reaction-13 tally to complete this comparison.\n";
}

void Particle::DumpD2pTrackLengthTri()
{
	if (this != &D2 || MeshMode != 3)
		return;

	double local_integral = 0.;
	double track_integral = 0.;
	double sum_p_ion = 0.;
	double sum_p_cx = 0.;
	double sum_p_cxdt = 0.;
	double sum_d2_inventory = 0.;
	double p_weighted_te_sum = 0.;
	double p_weighted_ne_sum = 0.;
	double d2_inventory_te_ge_5 = 0.;
	double p_total_te_ge_5 = 0.;
	ofstream out(Outputpath + "D2p_track_length_Tri.csv");
	out << std::setprecision(17);
	out << "tri,b2_i,b2_j,triVolume_m3,n_D2p_local_balance_m-3,"
		   "n_D2p_track_length_m-3,ratio_track_to_local\n";
	ofstream production(Outputpath + "D2p_production_capability_Tri.csv");
	production << std::setprecision(17);
	production << "tri,b2_i,b2_j,triVolume_m3,ne_m3,Te_eV,n_D2_m-3,"
				  "n_D2p_local_balance_m-3,n_D2p_track_length_m-3,"
				  "P_Ion_D2_s-1,P_CX_D2_s-1,P_CXDT_D2_s-1,P_total_D2p_s-1,"
				  "D2p_DS1_weight,D2p_DS2_weight,D2p_DS3_weight,"
				  "D2p_boundary_loss_weight,D2p_total_fate_weight,frac_DS2_weight,"
				  "nu_Ion_D2_effective_s-1,nu_CX_D2_effective_s-1,Te_ge_5_flag,"
				  "P_Ion_D2_per_m3_s-1,P_CX_D2_per_m3_s-1,P_CXDT_D2_per_m3_s-1\n";
	for (int tri = 0; tri < Grid4.num_tris(); ++tri)
	{
		if (!Grid4.if_in_plasmagrid(tri))
			continue;
		const int i = Grid4.b2_index(tri, 0);
		const int j = Grid4.b2_index(tri, 1);
		const double volume = Grid4.triVolume(tri);
		const double electron_density = ne[i][j];
		const double electron_temperature = Te[i][j];
		const double d2_density = volume > 0. ? Tri_n_[tri][0] : 0.;
		const double local_density = volume > 0. ? Tri_n_[tri][1] : 0.;
		const double track_density =
			volume > 0. && tri < static_cast<int>(Tri_D2p_track_time_.size())
				? Tri_D2p_track_time_[tri] / volume
				: 0.;
		const double ratio = local_density > 0. ? track_density / local_density : 0.;
		const double p_ion = Ion_[0].Sn(tri);
		const double p_cx = CX_[0].Sn(tri);
		const double p_cxdt = (K_DT && K_CX_DT) ? CX_DT_[0].Sn(tri) : 0.;
		const double p_total = p_ion + p_cx + p_cxdt;
		const double tri_ds1_weight = Tri_D2p_DS_weight_[tri][0];
		const double tri_ds2_weight = Tri_D2p_DS_weight_[tri][1];
		const double tri_ds3_weight = Tri_D2p_DS_weight_[tri][2];
		const double tri_boundary_weight = Tri_D2p_boundary_loss_weight_[tri];
		const double tri_total_fate_weight =
			tri_ds1_weight + tri_ds2_weight + tri_ds3_weight + tri_boundary_weight;
		const double tri_frac_ds2_weight =
			tri_total_fate_weight > 0. ? tri_ds2_weight / tri_total_fate_weight : 0.;
		const double p_ion_per_volume = volume > 0. ? p_ion / volume : 0.;
		const double p_cx_per_volume = volume > 0. ? p_cx / volume : 0.;
		const double p_cxdt_per_volume = volume > 0. ? p_cxdt / volume : 0.;
		const double nu_ion_effective =
			d2_density > 0. ? p_ion_per_volume / d2_density : 0.;
		const double nu_cx_effective =
			d2_density > 0. ? p_cx_per_volume / d2_density : 0.;
		const int te_ge_5 = electron_temperature >= 5. ? 1 : 0;

		local_integral += local_density * volume;
		track_integral += track_density * volume;
		sum_p_ion += p_ion;
		sum_p_cx += p_cx;
		sum_p_cxdt += p_cxdt;
		sum_d2_inventory += d2_density * volume;
		p_weighted_te_sum += p_total * electron_temperature;
		p_weighted_ne_sum += p_total * electron_density;
		if (te_ge_5)
		{
			d2_inventory_te_ge_5 += d2_density * volume;
			p_total_te_ge_5 += p_total;
		}

		out << tri << ',' << i << ',' << j << ',' << volume << ',' << local_density << ','
			<< track_density << ',' << ratio << '\n';
		production << tri << ',' << i << ',' << j << ',' << volume << ','
				   << electron_density << ',' << electron_temperature << ',' << d2_density << ','
				   << local_density << ',' << track_density << ','
				   << p_ion << ',' << p_cx << ',' << p_cxdt << ',' << p_total << ','
				   << tri_ds1_weight << ',' << tri_ds2_weight << ',' << tri_ds3_weight << ','
				   << tri_boundary_weight << ',' << tri_total_fate_weight << ','
				   << tri_frac_ds2_weight << ','
				   << nu_ion_effective << ',' << nu_cx_effective << ',' << te_ge_5 << ','
				   << p_ion_per_volume << ',' << p_cx_per_volume << ','
				   << p_cxdt_per_volume << '\n';
	}

	const double global_ratio = local_integral > 0. ? track_integral / local_integral : 0.;
	const double sum_p_total = sum_p_ion + sum_p_cx + sum_p_cxdt;
	const double created_total_weight =
		D2p_created_by_ion_weight_ + D2p_created_by_cx_weight_;
	const double total_fate_weight =
		D2p_DS_weight_[0] + D2p_DS_weight_[1] + D2p_DS_weight_[2] +
		D2p_boundary_loss_weight_ + D2p_max_steps_loss_weight_;
	const double frac_ds1_weight =
		total_fate_weight > 0. ? D2p_DS_weight_[0] / total_fate_weight : 0.;
	const double frac_ds2_weight =
		total_fate_weight > 0. ? D2p_DS_weight_[1] / total_fate_weight : 0.;
	const double frac_ds3_weight =
		total_fate_weight > 0. ? D2p_DS_weight_[2] / total_fate_weight : 0.;
	const double frac_boundary_weight =
		total_fate_weight > 0. ? D2p_boundary_loss_weight_ / total_fate_weight : 0.;
	const double mean_segment_dt =
		D2p_track_steps_ > 0 ? D2p_sum_segment_dt_ / D2p_track_steps_ : 0.;
	const double mean_segment_length =
		D2p_track_steps_ > 0 ? D2p_sum_segment_length_ / D2p_track_steps_ : 0.;
	const double max_charge_speed_fraction =
		D2pMaxAllowedSpeed > 0. ? D2p_max_charge_speed_ / D2pMaxAllowedSpeed : 0.;
	double low_speed_weight_dt_fraction[4]{0., 0., 0., 0.};
	for (int threshold = 0; threshold < 4; ++threshold)
		low_speed_weight_dt_fraction[threshold] =
			D2p_sum_weight_segment_dt_ > 0.
				? D2p_low_charge_speed_weight_dt_[threshold] /
					  D2p_sum_weight_segment_dt_
				: 0.;

	ofstream summary(Outputpath + "D2p_track_length_summary.csv");
	summary << std::setprecision(17);
	summary << "volume_integral_n_D2p_local_balance,"
			   "volume_integral_n_D2p_track_length,ratio_track_to_local_global,"
			   "D2p_created_by_ion,D2p_created_by_cx,D2p_track_steps,"
			   "D2p_DS1_events,D2p_DS2_events,D2p_DS3_events,"
			   "D2p_boundary_loss,D2p_max_steps_loss,"
			   "sum_P_Ion_D2_Tri,sum_P_CX_D2_Tri,sum_P_CXDT_D2_Tri,sum_P_total_D2p_Tri,"
			   "D2p_created_by_ion_weight,D2p_created_by_cx_weight,D2p_created_total_weight,"
			   "D2p_DS1_weight,D2p_DS2_weight,D2p_DS3_weight,"
			   "D2p_boundary_loss_weight,D2p_total_fate_weight,"
			   "frac_DS1_weight,frac_DS2_weight,frac_DS3_weight,frac_boundary_weight,"
			   "D2p_segment_count,sum_represented_weight_segment_dt,"
			   "sum_represented_weight_segment_length,"
			   "sum_represented_weight_abs_V_charge,"
			   "sum_represented_weight_abs_V_neutral_before,"
			   "sum_represented_weight_segment_length_over_dt,"
			   "fallback_to_neutral_velocity_count,fallback_to_neutral_velocity_weight,"
			   "mean_segment_dt,mean_segment_length,min_abs_V_charge,max_abs_V_charge,"
			   "max_allowed_D2p_speed,max_abs_V_charge_fraction_of_allowed,"
			   "count_abs_V_charge_lt_1,sum_weight_dt_abs_V_charge_lt_1,"
			   "count_abs_V_charge_lt_10,sum_weight_dt_abs_V_charge_lt_10,"
			   "count_abs_V_charge_lt_100,sum_weight_dt_abs_V_charge_lt_100,"
			   "count_abs_V_charge_lt_1000,sum_weight_dt_abs_V_charge_lt_1000,"
			   "fraction_weight_dt_abs_V_charge_lt_1,"
			   "fraction_weight_dt_abs_V_charge_lt_10,"
			   "fraction_weight_dt_abs_V_charge_lt_100,"
			   "fraction_weight_dt_abs_V_charge_lt_1000\n";
	summary << local_integral << ',' << track_integral << ',' << global_ratio << ','
			<< D2p_created_by_ion_ << ',' << D2p_created_by_cx_ << ',' << D2p_track_steps_ << ','
			<< D2p_DS_events_[0] << ',' << D2p_DS_events_[1] << ',' << D2p_DS_events_[2] << ','
			<< D2p_boundary_loss_ << ',' << D2p_max_steps_loss_ << ','
			<< sum_p_ion << ',' << sum_p_cx << ',' << sum_p_cxdt << ',' << sum_p_total << ','
			<< D2p_created_by_ion_weight_ << ',' << D2p_created_by_cx_weight_ << ','
			<< created_total_weight << ','
			<< D2p_DS_weight_[0] << ',' << D2p_DS_weight_[1] << ',' << D2p_DS_weight_[2] << ','
			<< D2p_boundary_loss_weight_ << ',' << total_fate_weight << ','
			<< frac_ds1_weight << ',' << frac_ds2_weight << ',' << frac_ds3_weight << ','
			<< frac_boundary_weight << ',' << D2p_track_steps_ << ','
			<< D2p_sum_weight_segment_dt_ << ',' << D2p_sum_weight_segment_length_ << ','
			<< D2p_sum_weight_charge_speed_ << ',' << D2p_sum_weight_neutral_speed_ << ','
			<< D2p_sum_weight_segment_speed_ << ','
			<< D2p_fallback_to_neutral_velocity_count_ << ','
			<< D2p_fallback_to_neutral_velocity_weight_ << ','
			<< mean_segment_dt << ',' << mean_segment_length << ','
			<< D2p_min_charge_speed_ << ',' << D2p_max_charge_speed_ << ','
			<< D2pMaxAllowedSpeed << ',' << max_charge_speed_fraction << ','
			<< D2p_low_charge_speed_count_[0] << ','
			<< D2p_low_charge_speed_weight_dt_[0] << ','
			<< D2p_low_charge_speed_count_[1] << ','
			<< D2p_low_charge_speed_weight_dt_[1] << ','
			<< D2p_low_charge_speed_count_[2] << ','
			<< D2p_low_charge_speed_weight_dt_[2] << ','
			<< D2p_low_charge_speed_count_[3] << ','
			<< D2p_low_charge_speed_weight_dt_[3] << ','
			<< low_speed_weight_dt_fraction[0] << ','
			<< low_speed_weight_dt_fraction[1] << ','
			<< low_speed_weight_dt_fraction[2] << ','
			<< low_speed_weight_dt_fraction[3] << '\n';

	ofstream fate(Outputpath + "D2p_mesh3_tracking_fate_summary.csv");
	fate << std::setprecision(17);
	fate << "fate,weighted_value_s-1,raw_events\n"
		 << "D2p_created_by_ion," << D2p_created_by_ion_weight_ << ','
		 << D2p_created_by_ion_ << '\n'
		 << "D2p_created_by_cx," << D2p_created_by_cx_weight_ << ','
		 << D2p_created_by_cx_ << '\n'
		 << "D2p_DS1_events," << D2p_DS_weight_[0] << ',' << D2p_DS_events_[0] << '\n'
		 << "D2p_DS2_events," << D2p_DS_weight_[1] << ',' << D2p_DS_events_[1] << '\n'
		 << "D2p_DS3_events," << D2p_DS_weight_[2] << ',' << D2p_DS_events_[2] << '\n'
		 << "D2p_secondary_neutral_D_from_DS2," << D2p_secondary_D_weight_[0] << ','
		 << D2p_secondary_D_events_[0] << '\n'
		 << "D2p_secondary_neutral_D_from_DS3," << D2p_secondary_D_weight_[1] << ','
		 << D2p_secondary_D_events_[1] << '\n'
		 << "D2p_secondary_neutral_D_ionized_from_DS2," << D2p_secondary_D_ionized_weight_[0] << ','
		 << D2p_secondary_D_ionized_events_[0] << '\n'
		 << "D2p_secondary_neutral_D_ionized_from_DS3," << D2p_secondary_D_ionized_weight_[1] << ','
		 << D2p_secondary_D_ionized_events_[1] << '\n'
		 << "D2p_secondary_neutral_D_wall_from_DS2," << D2p_secondary_D_wall_weight_[0] << ','
		 << D2p_secondary_D_wall_events_[0] << '\n'
		 << "D2p_secondary_neutral_D_wall_from_DS3," << D2p_secondary_D_wall_weight_[1] << ','
		 << D2p_secondary_D_wall_events_[1] << '\n'
		 << "D2p_secondary_neutral_D_target_from_DS2," << D2p_secondary_D_target_weight_[0] << ','
		 << D2p_secondary_D_target_events_[0] << '\n'
		 << "D2p_secondary_neutral_D_target_from_DS3," << D2p_secondary_D_target_weight_[1] << ','
		 << D2p_secondary_D_target_events_[1] << '\n'
		 << "D2p_secondary_neutral_D_boundary_other_from_DS2," << D2p_secondary_D_boundary_other_weight_[0] << ','
		 << D2p_secondary_D_boundary_other_events_[0] << '\n'
		 << "D2p_secondary_neutral_D_boundary_other_from_DS3," << D2p_secondary_D_boundary_other_weight_[1] << ','
		 << D2p_secondary_D_boundary_other_events_[1] << '\n'
		 << "D2p_boundary_loss," << D2p_boundary_loss_weight_ << ','
		 << D2p_boundary_loss_ << '\n'
		 << "D2p_max_steps_loss," << D2p_max_steps_loss_weight_ << ','
		 << D2p_max_steps_loss_ << '\n';

	ofstream initial_velocity(Outputpath + "D2p_initial_velocity_audit.csv");
	initial_velocity << std::setprecision(17);
	initial_velocity
		<< "source_channel,raw_events,weighted_value_s-1,"
		   "mean_abs_V_neutral_before,mean_abs_V_charge_initial,"
		   "mean_abs_v_parallel,mean_abs_v_perp,"
		   "mean_E_neutral_before_eV,mean_E_charge_initial_eV,"
		   "min_abs_V_charge_initial,max_abs_V_charge_initial,"
		   "current_velocity_model\n";
	for (int source = 0; source < 2; ++source)
	{
		const double weight = D2p_initial_velocity_weight_[source];
		initial_velocity
			<< (source == 0 ? "Ion_D2" : "CX_D2") << ','
			<< D2p_initial_velocity_events_[source] << ',' << weight << ','
			<< (weight > 0. ? D2p_initial_sum_weight_neutral_speed_[source] / weight : 0.) << ','
			<< (weight > 0. ? D2p_initial_sum_weight_charge_speed_[source] / weight : 0.) << ','
			<< (weight > 0. ? D2p_initial_sum_weight_abs_v_parallel_[source] / weight : 0.) << ','
			<< (weight > 0. ? D2p_initial_sum_weight_v_perp_[source] / weight : 0.) << ','
			<< (weight > 0. ? D2p_initial_sum_weight_neutral_energy_[source] / weight : 0.) << ','
			<< (weight > 0. ? D2p_initial_sum_weight_charge_energy_[source] / weight : 0.) << ','
			<< D2p_initial_min_charge_speed_[source] << ','
			<< D2p_initial_max_charge_speed_[source] << ','
			<< "charged_parallel_projection_of_D2_neutral_velocity\n";
	}

	ofstream velocity_counterfactual(
		Outputpath + "D2p_velocity_counterfactual_summary.csv");
	velocity_counterfactual << std::setprecision(17);
	velocity_counterfactual
		<< "volume_integral_n_track_current,"
		   "volume_integral_n_track_using_neutral_speed_for_dt,"
		   "volume_integral_n_track_using_charge_speed_for_dt,"
		   "volume_integral_n_track_using_fixed_ion_thermal_speed,"
		   "CX_D2_if_inherit_neutral,CX_D2_if_sample_ion_thermal\n";
	velocity_counterfactual
		<< track_integral << ','
		<< D2p_sum_weight_length_over_neutral_speed_ << ','
		<< D2p_sum_weight_length_over_charge_speed_ << ','
		<< D2p_sum_weight_length_over_ion_thermal_speed_ << ','
		<< D2p_CX_sum_weight_length_over_neutral_speed_ << ','
		<< D2p_CX_sum_weight_length_over_ion_thermal_speed_ << '\n';

	ofstream production_summary(Outputpath + "D2p_production_capability_summary.csv");
	production_summary << std::setprecision(17);
	production_summary << "sum_n_D2_inventory,sum_P_Ion_D2,sum_P_CX_D2,sum_P_total_D2p,"
						  "P_weighted_Te,P_weighted_ne,D2_inventory_fraction_Te_ge_5eV,"
						  "P_total_fraction_Te_ge_5eV\n";
	production_summary
		<< sum_d2_inventory << ',' << sum_p_ion << ',' << sum_p_cx << ',' << sum_p_total << ','
		<< (sum_p_total > 0. ? p_weighted_te_sum / sum_p_total : 0.) << ','
		<< (sum_p_total > 0. ? p_weighted_ne_sum / sum_p_total : 0.) << ','
		<< (sum_d2_inventory > 0. ? d2_inventory_te_ge_5 / sum_d2_inventory : 0.) << ','
		<< (sum_p_total > 0. ? p_total_te_ge_5 / sum_p_total : 0.) << '\n';
}

void Particle::UseD2pTransportDensityForOutput()
{
	if (this != &D2 || MeshMode != 3 || K_D2Flight != 1)
		return;

	std::vector<std::vector<double>> b2_track_integral(
		N_poloidal, std::vector<double>(N_radial, 0.0));
	for (int i = 0; i < N_poloidal; ++i)
		for (int j = 0; j < N_radial; ++j)
			n_[i][j][1] = 0.0;

	for (int tri = 0; tri < Grid4.num_tris(); ++tri)
	{
		const double volume = Grid4.triVolume(tri);
		const double track_integral =
			tri < static_cast<int>(Tri_D2p_track_time_.size())
				? Tri_D2p_track_time_[tri]
				: 0.0;
		Tri_n_[tri][1] = volume > 0.0 ? track_integral / volume : 0.0;

		if (!Grid4.if_in_plasmagrid(tri))
			continue;
		const int i = Grid4.b2_index(tri, 0);
		const int j = Grid4.b2_index(tri, 1);
		if (i >= 0 && i < N_poloidal && j >= 0 && j < N_radial)
			b2_track_integral[i][j] += track_integral;
	}

	for (int i = 0; i < N_poloidal; ++i)
		for (int j = 0; j < N_radial; ++j)
			if (Volume[i][j] > 0.0)
				n_[i][j][1] = b2_track_integral[i][j] / Volume[i][j];
}

void Particle::AuditD2pSecondaryDBoundaryHit(int origin_channel,
											 int boundary_type,
											 double represented_weight)
{
	if (this != &D2)
		return;
	const int product_index =
		origin_channel >= 1 && origin_channel <= 2 ? origin_channel - 1 : -1;
	if (product_index < 0)
		return;
	if (boundary_type == 11)
	{
		++D2p_secondary_D_wall_events_[product_index];
		D2p_secondary_D_wall_weight_[product_index] += represented_weight;
	}
	else if (boundary_type == 1)
	{
		++D2p_secondary_D_target_events_[product_index];
		D2p_secondary_D_target_weight_[product_index] += represented_weight;
	}
	else
	{
		++D2p_secondary_D_boundary_other_events_[product_index];
		D2p_secondary_D_boundary_other_weight_[product_index] += represented_weight;
	}
}

void Particle::AppendSourceStratumSummary(std::ostream &out) const
{
	for (int charge = 0; charge <= MaxCharge_; ++charge)
	{
		for (std::size_t source = 0; source < static_cast<std::size_t>(SourceStratum::Count); ++source)
		{
			out << name_ << ',' << charge << ','
				<< sourceStratumName(static_cast<SourceStratum>(source)) << ','
				<< launchedWeightByStratum_[charge][source] << ','
				<< launchedEventsByStratum_[charge][source] << ','
				<< b2TrackLengthByStratum_[charge][source] << ','
				<< triTrackLengthByStratum_[charge][source] << ','
				<< b2EnergyByStratum_[charge][source] << ','
				<< triEnergyByStratum_[charge][source] << ','
				<< (b2TrackLengthByStratum_[charge][source] > 0.0
						? (2.0 / 3.0) * b2EnergyByStratum_[charge][source] /
							b2TrackLengthByStratum_[charge][source]
						: 0.0) << ','
				<< (triTrackLengthByStratum_[charge][source] > 0.0
						? (2.0 / 3.0) * triEnergyByStratum_[charge][source] /
							triTrackLengthByStratum_[charge][source]
						: 0.0) << '\n';
		}
	}
}

void Particle::WriteB2SourceStratumDensity(const string &path, int charge) const
{
	if (charge < 0 || charge > MaxCharge_)
		return;
	std::ofstream out(path);
	out << std::setprecision(17);
	out << "i,j,source_stratum,track_length_inventory,density_m-3\n";
	const std::size_t source_count =
		static_cast<std::size_t>(SourceStratum::Count);
	for (int i = 0; i < N_poloidal; ++i)
		for (int j = 0; j < N_radial; ++j)
			for (std::size_t source = 0; source < source_count; ++source)
			{
				const std::size_t index =
					gridScalarIndex(i, j, charge) * source_count + source;
				const double inventory = b2TrackLengthByCellAndStratum_[index];
				const double density = Volume[i][j] > 0.0
					? inventory / Volume[i][j]
					: 0.0;
				out << i << ',' << j << ','
					<< sourceStratumName(static_cast<SourceStratum>(source)) << ','
					<< inventory << ',' << density << '\n';
			}
}

int Particle::NowZone()
{
	double X_Temp[3] = {X_new_[0], X_new_[1], X_new_[2]};
	int Z1 = Zone_, Z2;
	for (int i = 0; i < 3; i++)
		X_new_[i] = X_[i];
	if (K_GRID)
		Grid1.Find(X_new_, &Zone_, XY_);
	else
		Find();
	Z2 = Zone_;
	Zone_ = Z1;
	for (int i = 0; i < 3; i++)
		X_new_[i] = X_Temp[i];
	return Z2;
}

void Particle::Clear(int n)
{
	if (n == 0)
	{
		trackLengthEstimatorAudit_ = {};
		for (auto &weights : launchedWeightByStratum_)
			weights.fill(0.0);
		for (auto &events : launchedEventsByStratum_)
			events.fill(0);
		for (auto &track_length : b2TrackLengthByStratum_)
			track_length.fill(0.0);
		for (auto &track_length : pendingB2TrackLengthByStratum_)
			track_length.fill(0.0);
		for (auto &energy : b2EnergyByStratum_)
			energy.fill(0.0);
		for (auto &energy : pendingB2EnergyByStratum_)
			energy.fill(0.0);
		std::fill(b2TrackLengthByCellAndStratum_.begin(),
				  b2TrackLengthByCellAndStratum_.end(), 0.0);
		std::fill(pendingB2TrackLengthByCellAndStratum_.begin(),
				  pendingB2TrackLengthByCellAndStratum_.end(), 0.0);
		for (auto &track_length : triTrackLengthByStratum_)
			track_length.fill(0.0);
		for (auto &track_length : pendingTriTrackLengthByStratum_)
			track_length.fill(0.0);
		for (auto &energy : triEnergyByStratum_)
			energy.fill(0.0);
		for (auto &energy : pendingTriEnergyByStratum_)
			energy.fill(0.0);
		std::fill(targetLaunchAudit_.begin(), targetLaunchAudit_.end(),
				  TargetLaunchAudit{});
		if (this == &D)
			D_TargetLaunchSpectrum.clear();
		else if (this == &D2)
			D2_TargetLaunchSpectrum.clear();
		std::fill(wallReemissionAudit_.begin(), wallReemissionAudit_.end(),
				  SurfaceReemissionAudit{});
		std::fill(targetReemissionAudit_.begin(), targetReemissionAudit_.end(),
				  SurfaceReemissionAudit{});
		std::fill(wallReemissionByPrimarySourceAudit_.begin(),
				  wallReemissionByPrimarySourceAudit_.end(),
				  SurfaceReemissionAudit{});
		std::fill(targetReemissionByPrimarySourceAudit_.begin(),
				  targetReemissionByPrimarySourceAudit_.end(),
				  SurfaceReemissionAudit{});
		std::fill(wallSideImpactAudit_.begin(), wallSideImpactAudit_.end(),
				  WallSideImpactAudit{});
		std::fill(targetReturnAudit_.begin(), targetReturnAudit_.end(),
				  TargetReturnAudit{});
		std::fill(targetImpactBySourceAudit_.begin(),
				  targetImpactBySourceAudit_.end(), TargetImpactSourceAudit{});
		std::fill(targetImpactTransitionAudit_.begin(),
				  targetImpactTransitionAudit_.end(), TargetImpactTransitionAudit{});
		target_reemission_generation_ = -1;
		distance_since_target_emission_ = 0.;
		time_since_target_emission_ = 0.;
		last_reflection_surface_type_ = -1;
		last_reflection_surface_index_ = -1;
		reflection_generation_ = -1;
		std::fill(Tri_D2p_track_time_.begin(), Tri_D2p_track_time_.end(), 0.0);
		std::fill(Tri_D2p_DS_weight_.begin(), Tri_D2p_DS_weight_.end(),
				  std::array<double, 3>{0.0, 0.0, 0.0});
		std::fill(Tri_D2p_boundary_loss_weight_.begin(),
				  Tri_D2p_boundary_loss_weight_.end(), 0.0);
		std::fill(cxProductSourceTri_.begin(),
				  cxProductSourceTri_.end(), 0.0);
		std::fill(cxHighEnergyProductSourceTri_.begin(),
				  cxHighEnergyProductSourceTri_.end(), 0.0);
		std::fill(cxFirstProductSourceTri_.begin(),
				  cxFirstProductSourceTri_.end(), 0.0);
		std::fill(cxSubsequentProductSourceTri_.begin(),
				  cxSubsequentProductSourceTri_.end(), 0.0);
		std::fill(cxFirstHighEnergyProductSourceTri_.begin(),
				  cxFirstHighEnergyProductSourceTri_.end(), 0.0);
		std::fill(cxSubsequentHighEnergyProductSourceTri_.begin(),
				  cxSubsequentHighEnergyProductSourceTri_.end(), 0.0);
		cxProductSourceTriByChannel_.clear();
		cxHighEnergyProductSourceTriByChannel_.clear();
		cx_fate_pending_ = false;
		high_energy_cx_fate_pending_ = false;
		subsequent_cx_transition_pending_ = false;
		subsequent_cx_previous_birth_triangle_ = -1;
		subsequent_cx_previous_birth_energy_bin_ = -1;
		subsequent_cx_previous_source_ = 0;
		subsequent_cx_fate_triangle_ = -1;
		subsequent_cx_pre_energy_eV_ = 0.;
		for (double &component : subsequent_cx_pre_velocity_)
			component = 0.;
		subsequent_cx_represented_weight_ = 0.;
		collision_incoming_state_valid_ = false;
		collision_incoming_energy_eV_ = 0.;
		for (double &component : collision_incoming_velocity_)
			component = 0.;
		charged_intermediate_since_last_cx_ = false;
		cxBirthTallies_.clear();
		cxBirthFateTallies_.clear();
		cxBirthFateLocationTallies_.clear();
		cxSubsequentTransitionTallies_.clear();
		// pilot histories are removed here like every other tally
		cx_count_ion_weight_.clear();
		cx_count_ion_events_.clear();
		cxHistoryActive_ = false;
		cxActiveHistoryId_ = 0;
		cxActiveHistorySamplingStratum_ = 0;
		cxActiveHistoryBirthScores_.clear();
		cxActiveHistoryFateScores_.clear();
		cxActiveHistoryDirectionBirthScores_.clear();
		cxActiveHistoryDirectionFateScores_.clear();
		cxHistoryCountBySamplingStratum_.clear();
		cxBirthHistoryMoments_.clear();
		cxFateHistoryMoments_.clear();
		cxDirectionBirthHistoryMoments_.clear();
		cxDirectionFateHistoryMoments_.clear();
		highEnergyCxFateEvents_.fill(0);
		highEnergyCxFateWeight_.fill(0.);
		highEnergyCxFateEventsByChannel_.clear();
		highEnergyCxFateWeightByChannel_.clear();
		D2p_created_by_ion_ = 0;
		D2p_created_by_cx_ = 0;
		D2p_track_steps_ = 0;
		D2p_DS_events_[0] = 0;
		D2p_DS_events_[1] = 0;
		D2p_DS_events_[2] = 0;
		D2p_boundary_loss_ = 0;
		D2p_max_steps_loss_ = 0;
		D2p_current_flight_steps_ = 0;
		D2p_created_by_ion_weight_ = 0.;
		D2p_created_by_cx_weight_ = 0.;
		D2p_DS_weight_[0] = 0.;
		D2p_DS_weight_[1] = 0.;
		D2p_DS_weight_[2] = 0.;
		D2p_secondary_D_events_[0] = 0;
		D2p_secondary_D_events_[1] = 0;
		D2p_secondary_D_weight_[0] = 0.;
		D2p_secondary_D_weight_[1] = 0.;
		D2p_secondary_D_ionized_events_[0] = 0;
		D2p_secondary_D_ionized_events_[1] = 0;
		D2p_secondary_D_ionized_weight_[0] = 0.;
		D2p_secondary_D_ionized_weight_[1] = 0.;
		D2p_secondary_D_wall_events_[0] = 0;
		D2p_secondary_D_wall_events_[1] = 0;
		D2p_secondary_D_target_events_[0] = 0;
		D2p_secondary_D_target_events_[1] = 0;
		D2p_secondary_D_boundary_other_events_[0] = 0;
		D2p_secondary_D_boundary_other_events_[1] = 0;
		D2p_secondary_D_wall_weight_[0] = 0.;
		D2p_secondary_D_wall_weight_[1] = 0.;
		D2p_secondary_D_target_weight_[0] = 0.;
		D2p_secondary_D_target_weight_[1] = 0.;
		D2p_secondary_D_boundary_other_weight_[0] = 0.;
		D2p_secondary_D_boundary_other_weight_[1] = 0.;
		D2p_boundary_loss_weight_ = 0.;
		D2p_max_steps_loss_weight_ = 0.;
		D2p_sum_weight_segment_dt_ = 0.;
		D2p_sum_weight_segment_length_ = 0.;
		D2p_sum_weight_charge_speed_ = 0.;
		D2p_sum_weight_neutral_speed_ = 0.;
		D2p_sum_weight_segment_speed_ = 0.;
		D2p_fallback_to_neutral_velocity_count_ = 0;
		D2p_fallback_to_neutral_velocity_weight_ = 0.;
		D2p_sum_segment_dt_ = 0.;
		D2p_sum_segment_length_ = 0.;
		D2p_min_charge_speed_ = 0.;
		D2p_max_charge_speed_ = 0.;
		for (int source = 0; source < 2; ++source)
		{
			D2p_initial_velocity_events_[source] = 0;
			D2p_initial_velocity_weight_[source] = 0.;
			D2p_initial_sum_weight_neutral_speed_[source] = 0.;
			D2p_initial_sum_weight_charge_speed_[source] = 0.;
			D2p_initial_sum_weight_abs_v_parallel_[source] = 0.;
			D2p_initial_sum_weight_v_perp_[source] = 0.;
			D2p_initial_sum_weight_neutral_energy_[source] = 0.;
			D2p_initial_sum_weight_charge_energy_[source] = 0.;
			D2p_initial_min_charge_speed_[source] = 0.;
			D2p_initial_max_charge_speed_[source] = 0.;
		}
		D2p_sum_weight_length_over_neutral_speed_ = 0.;
		D2p_sum_weight_length_over_charge_speed_ = 0.;
		D2p_sum_weight_length_over_ion_thermal_speed_ = 0.;
		D2p_CX_sum_weight_length_over_neutral_speed_ = 0.;
		D2p_CX_sum_weight_length_over_ion_thermal_speed_ = 0.;
		for (int threshold = 0; threshold < 4; ++threshold)
		{
			D2p_low_charge_speed_count_[threshold] = 0;
			D2p_low_charge_speed_weight_dt_[threshold] = 0.;
		}
		D2p_current_created_by_cx_ = false;
		neutral_stall_loss_events_ = 0;
		neutral_stall_loss_weight_ = 0.;
		core_loss_events_ = 0;
		core_loss_weight_ = 0.;
		neutral_launch_outside_loss_events_ = 0;
		neutral_launch_outside_loss_weight_ = 0.;
		caltrace_lost_loss_events_ = 0;
		caltrace_lost_loss_weight_ = 0.;
		caltrace_invalid_loss_events_ = 0;
		caltrace_invalid_loss_weight_ = 0.;
		wall_nearest_fallback_events_ = 0;
		wall_nearest_fallback_weight_ = 0.;
		in_additional_cell_ = false;
		additional_cell_exit_tag_ = 0;
		additional_cell_exit_events_ = 0;
		additional_cell_exit_weight_ = 0.;
		additional_cell_reentry_events_ = 0;
		additional_cell_reentry_weight_ = 0.;
		additional_cell_wall_events_ = 0;
		additional_cell_wall_weight_ = 0.;
		additional_cell_target_events_ = 0;
		additional_cell_target_weight_ = 0.;
		additional_cell_no_hit_loss_events_ = 0;
		additional_cell_no_hit_loss_weight_ = 0.;
		additional_cell_open_escape_events_ = 0;
		additional_cell_open_escape_weight_ = 0.;
		elastic_h0_sample_events_ = 0;
		elastic_h0_sample_weight_ = 0.;
		elastic_h0_refined_bracket_events_ = 0;
		elastic_h0_refined_bracket_weight_ = 0.;
		elastic_h0_fallback_events_ = 0;
		elastic_h0_fallback_weight_ = 0.;
		importance_region_ = -1;
		ww_importance_ = 0.;
		ww_region_ = -1;
		source_stratum_ = SourceStratum::Unknown;
		primary_source_stratum_ = SourceStratum::Unknown;
		D2p_origin_channel_ = 0;
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
				for (int k = 0; k < MaxCharge_ + 1; k++)
				{
					n_[i][j][k] = 0.;
					T_[i][j][k] = 0.;
					E_[i][j][k] = 0.;
					Sum_n_[i][j][k] = 0.;
					Sum_E_[i][j][k] = 0.;
					for (int k = 0; k < 7; k++)
					{
						Sum_n_array_[i][j][0][k] = 0;
					}
					for (int m = 0; m < 3; m++)
						V_Grid_[i][j][m][0] = 0.;
					for (int m = 0; m < 3; m++)
						Sum_V_[i][j][m][0] = 0.;
				}
		for (int i = 0; i < num_trimesh_; ++i)
			for (int charge = 0; charge < MaxCharge_ + 1; ++charge)
			{
				Tri_n_[i][charge] = 0.;
				Tri_T_[i][charge] = 0.;
				Tri_E_[i][charge] = 0.;
				Tri_Sum_n_[i][charge] = 0.;
				Tri_Sum_E_[i][charge] = 0.;
				Tri_Num_V_D_1_[i][charge] = 0.;
				for (int component = 0; component < 3; ++component)
				{
					Tri_V_Grid_[i][component][charge] = 0.;
					Tri_V_D_1_[i][component][charge] = 0.;
					Tri_Sum_V_[i][component][charge] = 0.;
					Tri_Sum_V_D_1_[i][component][charge] = 0.;
				}
			}
		Ion_[0].Clear();
		// std::cout << "Ion!" << endl;
		Rec_[1].Clear();
		// std::cout << "Rec!" << endl;
		CX_[0].Clear();
		// std::cout << "CX!" << endl;
		if (this == &H || this == &D || this == &T)
		{
			CX_DT_[0].Clear();
			R_with_H_[0].Clear();
			R_with_H2_[0].Clear();
		}
		if (this == &H2 || this == &D2 || this == &T2)
		{
			Ela_DT_[0].Clear();
			Ela_[0].Clear();
			// std::cout << "Ela!" << endl;
			Diss1_[0].Clear();
			// std::cout << "Diss1!" << endl;
			Diss2_[0].Clear();
			// std::cout << "Diss2!" << endl;
			Diss3_[0].Clear();
			// std::cout << "Diss3!" << endl;
			DS_[1][0].Clear();
			// std::cout << "DS1!" << endl;
			DS_[1][1].Clear();
			// std::cout << "DS2!" << endl;
			DS_[1][2].Clear();
			// std::cout << "DS3!" << endl;
		}
		R_with_H_[0].Clear();
		R_with_H2_[0].Clear();
	}
	if (K_Methane)
	{
		DS_[1][0].Clear();
		// std::cout << "DS1!" << endl;
		DS_[1][1].Clear();
		// std::cout << "DS2!" << endl;
		DS_[1][2].Clear();
		DS_[1][3].Clear();
	}
}

void Particle::Setdt(double dt1)
{
	dt_ = dt1;
}

double Particle::FlightTime()
{
	return dt_;
}

int Particle::Index(int i)
{
	return XY_[i];
}

double Particle::X(int i)
{
	return X_[i];
}

double Particle::X_new(int i)
{
	return X_new_[i];
}

double Particle::V(int i)
{
	return V_[i];
}

double Particle::Vreal(int i)
{
	if (Charge_ == 0)
		return V_[i];
	else
		return V_Charge_[i];
}

int Particle::XY(int i)
{
	return XY_[i];
}

int Particle::Tri_Index()
{
	return Tri_Index_;
}

/*int Particle::XY_new(int i)
{
	return XY_new_[i];
}*/

int Particle::boundary_start()
{
	return boundary_start_;
}

void Particle::SetXY(int i, int j)
{
	XY_[i] = j;
}

string Particle::name() { return name_; }

int Particle::fate(int i) { return fate_[i]; }

int Particle::sourcePar(int i) { return sourcePar_[i]; }

double Particle::CollProb(int i, int j, int k) { return CollProb_[i][j][k]; }

double Particle::CoreTotalcs(int i) { return CoreTotalcs_[i]; }

void Particle::calIonRateADAS(ADAS *ParColl)
{
	for (int i = 0; i < MaxCharge_; i++)
	{
		if (this == &H)
			Ion_[i].ADASInput(ParColl, i);
		if (this == &D)
			Ion_[i].ADASInput(ParColl, i, 1);
		if (this == &T)
			Ion_[i].ADASInput(ParColl, i, 1);
	}
}

void Particle::calRecRateADAS(ADAS *ParColl)
{
	for (int i = 1; i < MaxCharge_ + 1; i++)
	{
		if (this == &H)
			Rec_[i].ADASInput(ParColl, i - 1);
		if (this == &D)
			Rec_[i].ADASInput(ParColl, i - 1, 1);
		if (this == &T)
			Rec_[i].ADASInput(ParColl, i - 1, 1);
	}
}
void Particle::calCXRateADAS(ADAS *ParColl, int CX_cross)
{
	if (CX_cross == 0)
	{
		for (int i = 0; i < MaxCharge_; i++)
			CX_[i].ADASInput(ParColl, i);
	}
	else if (CX_cross == 1) // DT cross CX
		for (int i = 0; i < MaxCharge_; i++)
		{
			if (this == &D)
				CX_DT_[i].ADASInput(ParColl, i, 3, CX_cross);
			if (this == &T)
				CX_DT_[i].ADASInput(ParColl, i, 2, CX_cross);
		}
}

void Particle::AddWallEro(int num_Ero_wall)
{
	if (K_BenchmarkCore)
		return;
	// std::cout << "all" << endl;
	AlltoWall_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	if (fate_[0] == 1) //"CX"
	{
		if (CXtoWall_.begin()->CollSource() == 0)
		{
			CXtoWall_.begin()->setCollSource(sourcePar_[0]);
			// std::cout << "CXtowall1" << ", " << sourcePar_[0] << endl;
			CXtoWall_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		else
		{
			for (int i = 0; i < CXtoWall_.size(); i++)
			{
				if (sourcePar_[0] == CXtoWall_[i].CollSource())
				{
					// std::cout << "CXtowall2" << ", " << sourcePar_[0] << endl;
					CXtoWall_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
					return;
				}
			}
			CXtoWall_.push_back(WallEro());
			CXtoWall_.back().WallEroInit(CXtoWall_.begin()->num_wall(), CXtoWall_.begin()->N_p(), CXtoWall_.begin()->N_r());
			CXtoWall_.back().setCollSource(sourcePar_[0]);
			// std::cout << "CXtowall3" << ", " << sourcePar_[0] << endl;
			CXtoWall_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
		}
	}
	if (fate_[0] == 4) //"rec"
	{
		if (RectoWall_.begin()->CollSource() == 0)
		{
			RectoWall_.begin()->setCollSource(sourcePar_[0]);
			// std::cout << "Rectowall1" << endl;
			RectoWall_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		else
		{
			for (int i = 0; i < RectoWall_.size(); i++)
			{
				if (sourcePar_[0] == RectoWall_[i].CollSource())
				{
					// std::cout << "Rectowall2" << endl;
					RectoWall_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
					return;
				}
			}
			RectoWall_.push_back(WallEro());
			RectoWall_.back().WallEroInit(RectoWall_.begin()->num_wall(), RectoWall_.begin()->N_p(), RectoWall_.begin()->N_r());
			RectoWall_.back().setCollSource(sourcePar_[0]);
			// std::cout << "Rectowall3" << endl;
			RectoWall_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
		}
	}
}

void Particle::OutWallEro(int fate)
{
	string filename = Outputpath + fatename(fate) + "WallEro.h5";
	std::cout << filename << endl;
	H5File file(filename, H5F_ACC_TRUNC);
	hsize_t dimsf1[3], dimsf2[1]; /* dataset dimensions */
	dimsf1[2] = N_radial;
	dimsf1[1] = N_poloidal;
	if (fate == 1)
	{
		dimsf1[0] = CXtoWall_.begin()->num_wall();
		dimsf2[0] = CXtoWall_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		std::cout << CXtoWall_.size() << endl;
		for (int i = 0; i < CXtoWall_.size(); i++)
		{
			string groupname = "/" + sourcename(CXtoWall_[i].CollSource());
			std::cout << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoWall_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoWall_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoWall_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoWall_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == 4)
	{
		dimsf1[0] = RectoWall_.begin()->num_wall();
		dimsf2[0] = RectoWall_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int i = 0; i < RectoWall_.size(); i++)
		{
			string groupname = "/" + sourcename(RectoWall_[i].CollSource());
			std::cout << RectoWall_[i].CollSource() << '\t' << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoWall_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoWall_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoWall_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoWall_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == -1)
	{
		dimsf1[0] = AlltoWall_.begin()->num_wall();
		dimsf2[0] = AlltoWall_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoWall_.begin()->N(m, j, k);
		DataSet dataset1 = file.createDataSet("n", PredType::NATIVE_DOUBLE, dataspace1);
		dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoWall_.begin()->T(m, j, k);
		DataSet dataset2 = file.createDataSet("T", PredType::NATIVE_DOUBLE, dataspace1);
		dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoWall_.begin()->All_PartoWall[m];
		DataSet dataset3 = file.createDataSet("n_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoWall_.begin()->T_all(m);
		DataSet dataset4 = file.createDataSet("T_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
	}
}

void Particle::AddTargetEro(int num_Ero_wall)
{
	if (K_BenchmarkCore)
		return;
	const std::size_t source = static_cast<std::size_t>(primary_source_stratum_);
	const int fate = fate_[0];
	if (num_Ero_wall >= 0 && num_Ero_wall < TargetCount() &&
		source < static_cast<std::size_t>(SourceStratum::Count) &&
		fate >= 0 && fate < TargetImpactFateBins)
	{
		const std::size_t index =
			(static_cast<std::size_t>(num_Ero_wall) *
				 static_cast<std::size_t>(SourceStratum::Count) + source) *
				static_cast<std::size_t>(TargetImpactFateBins) +
			static_cast<std::size_t>(fate);
		TargetImpactSourceAudit &audit = targetImpactBySourceAudit_[index];
		const double represented_weight = Weight_ * NumPar_now;
		++audit.events;
		audit.represented_weight += represented_weight;
		audit.energy_weighted += represented_weight * 1.5 * Tn_;
	}
	if (num_Ero_wall >= 0 && num_Ero_wall < TargetCount())
	{
		const int target_count = TargetCount();
		int previous_bucket = target_count + 1;
		if (last_reflection_surface_type_ == 1 &&
			last_reflection_surface_index_ >= 0 &&
			last_reflection_surface_index_ < target_count)
			previous_bucket = last_reflection_surface_index_;
		else if (last_reflection_surface_type_ == 11)
			previous_bucket = target_count;
		const int generation = std::min(
			std::max(0, reflection_generation_),
			TargetTransitionGenerationBins - 1);
		const std::size_t index =
			(static_cast<std::size_t>(num_Ero_wall) *
				 static_cast<std::size_t>(target_count + 2) +
			 static_cast<std::size_t>(previous_bucket)) *
				static_cast<std::size_t>(TargetTransitionGenerationBins) +
			static_cast<std::size_t>(generation);
		TargetImpactTransitionAudit &audit = targetImpactTransitionAudit_[index];
		++audit.events;
		audit.represented_weight += Weight_ * NumPar_now;
	}
	// std::cout << "AlltoTarget1" << ", " << sourcePar_[0] << endl;
	AlltoTarget_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	if (fate_[0] == 1) //"CX"
	{
		if (CXtoTarget_.begin()->CollSource() == 0)
		{
			CXtoTarget_.begin()->setCollSource(sourcePar_[0]);

			// std::cout << "CXtoTarget1" << ", " << sourcePar_[0] << endl;
			CXtoTarget_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		for (int i = 0; i < CXtoTarget_.size(); i++)
		{
			if (sourcePar_[0] == CXtoTarget_[i].CollSource())
			{
				// std::cout << "CXtoTarget2" << ", " << sourcePar_[0] << endl;
				CXtoTarget_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
				return;
			}
		}
		CXtoTarget_.push_back(WallEro());
		CXtoTarget_.back().WallEroInit(CXtoTarget_.begin()->num_wall(), CXtoTarget_.begin()->N_p(), CXtoTarget_.begin()->N_r());
		CXtoTarget_.back().setCollSource(sourcePar_[0]);
		// std::cout << "CXtoTarget3" << ", " << sourcePar_[0] << endl;
		CXtoTarget_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	}
	if (fate_[0] == 4) //"rec"
	{
		if (RectoTarget_.begin()->CollSource() == 0)
		{
			RectoTarget_.begin()->setCollSource(sourcePar_[0]);
			// std::cout << "RectoTarget1" << ", " << sourcePar_[0] << endl;
			RectoTarget_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		for (int i = 0; i < RectoTarget_.size(); i++)
		{
			if (sourcePar_[0] == RectoTarget_[i].CollSource())
			{
				// std::cout << "RectoTarget2" << ", " << sourcePar_[0] << endl;
				RectoTarget_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
				return;
			}
		}
		RectoTarget_.push_back(WallEro());
		RectoTarget_.back().WallEroInit(RectoTarget_.begin()->num_wall(), RectoTarget_.begin()->N_p(), RectoTarget_.begin()->N_r());
		RectoTarget_.back().setCollSource(sourcePar_[0]);
		// std::cout << "RectoTarget3" << ", " << sourcePar_[0] << endl;
		RectoTarget_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	}
}

void Particle::WriteTargetImpactSummary(const string &path)
{
	if (AlltoTarget_.empty())
		return;
	ofstream out(path);
	if (!out)
		throw std::runtime_error("Cannot write target impact summary: " + path);
	out << "species,target,side,radial_index,incident_flux_s-1,"
		   "mean_Tn_eV,mean_kinetic_energy_eV\n";
	out << std::scientific << std::setprecision(12);
	const auto &target_stats = AlltoTarget_.front();
	for (std::size_t target = 0;
		 target < target_stats.All_PartoWall.size(); ++target)
	{
		const double mean_tn = target_stats.T_all(static_cast<int>(target));
		out << name_ << ',' << target << ','
			<< (TargetIsInner(static_cast<int>(target)) ? "inner" : TargetSideName(static_cast<int>(target)) == std::string("OT") ? "outer" : "wall")
			<< ',' << TargetLocalIndex(static_cast<int>(target)) << ','
			<< target_stats.All_PartoWall[target] << ','
			<< mean_tn << ',' << 1.5 * mean_tn << '\n';
	}
}

void Particle::WriteTargetImpactBySourceAudit(const string &path) const
{
	std::ofstream out(path);
	if (!out)
		throw std::runtime_error(
			"Cannot write target impact by source audit: " + path);
	out << "species,target,side,radial_index,primary_source_stratum,"
		   "last_fate,last_fate_name,events,incident_flux_s-1,"
		   "mean_kinetic_energy_eV\n";
	out << std::scientific << std::setprecision(12);
	for (int target = 0; target < TargetCount(); ++target)
		for (std::size_t source = 0;
			 source < static_cast<std::size_t>(SourceStratum::Count); ++source)
			for (int fate = 0; fate < TargetImpactFateBins; ++fate)
			{
				const std::size_t index =
					(static_cast<std::size_t>(target) *
						 static_cast<std::size_t>(SourceStratum::Count) + source) *
						static_cast<std::size_t>(TargetImpactFateBins) +
					static_cast<std::size_t>(fate);
				const TargetImpactSourceAudit &audit =
					targetImpactBySourceAudit_[index];
				const double mean_energy = audit.represented_weight > 0.
					? audit.energy_weighted / audit.represented_weight : 0.;
				out << name_ << ',' << target << ','
					<< TargetSideName(target) << ','
					<< TargetLocalIndex(static_cast<int>(target)) << ','
					<< sourceStratumName(static_cast<SourceStratum>(source)) << ','
					<< fate << ',' << fatename(fate) << ',' << audit.events << ','
					<< audit.represented_weight << ',' << mean_energy << '\n';
			}
}

void Particle::WriteTargetImpactTransitionAudit(const string &path) const
{
	std::ofstream out(path);
	if (!out)
		throw std::runtime_error(
			"Cannot write target impact transition audit: " + path);
	out << "species,target,side,radial_index,previous_surface_type,"
		   "previous_surface_index,reflection_generation_bin,events,"
		   "incident_flux_s-1\n";
	out << std::scientific << std::setprecision(12);
	const int target_count = TargetCount();
	for (int target = 0; target < target_count; ++target)
		for (int previous = 0; previous < target_count + 2; ++previous)
			for (int generation = 0;
				 generation < TargetTransitionGenerationBins; ++generation)
			{
				const std::size_t index =
					(static_cast<std::size_t>(target) *
						 static_cast<std::size_t>(target_count + 2) +
					 static_cast<std::size_t>(previous)) *
						static_cast<std::size_t>(TargetTransitionGenerationBins) +
					static_cast<std::size_t>(generation);
				const TargetImpactTransitionAudit &audit =
					targetImpactTransitionAudit_[index];
				if (audit.events == 0 && audit.represented_weight == 0.)
					continue;
				const char *previous_type = previous < target_count
					? "Target" : (previous == target_count ? "Wall" : "Unknown");
				const int previous_index = previous < target_count ? previous : -1;
				out << name_ << ',' << target << ','
					<< TargetSideName(target) << ','
					<< TargetLocalIndex(static_cast<int>(target)) << ',' << previous_type << ','
					<< previous_index << ','
					<< (generation == TargetTransitionGenerationBins - 1
							? std::to_string(generation) + "+"
							: std::to_string(generation))
					<< ',' << audit.events << ',' << audit.represented_weight << '\n';
			}
}

void Particle::recordTargetReturn(int target)
{
	if (target_reemission_generation_ < 0 || target < 0 || target >= TargetCount())
		return;
	const std::size_t source = static_cast<std::size_t>(primary_source_stratum_);
	if (source >= static_cast<std::size_t>(SourceStratum::Count))
		return;
	const int generation = std::min(
		target_reemission_generation_, TargetReturnGenerationBins - 1);
	const std::size_t index =
		(static_cast<std::size_t>(target) *
			 static_cast<std::size_t>(SourceStratum::Count) + source) *
			static_cast<std::size_t>(TargetReturnGenerationBins) +
		static_cast<std::size_t>(generation);
	if (index >= targetReturnAudit_.size())
		return;
	TargetReturnAudit &audit = targetReturnAudit_[index];
	const double represented_weight = diagnosticEventWeight();
	++audit.events;
	audit.represented_weight += represented_weight;
	audit.flight_distance_weighted +=
		represented_weight * distance_since_target_emission_;
	audit.flight_time_weighted +=
		represented_weight * time_since_target_emission_;
}

void Particle::WriteTargetReturnAudit(const string &path) const
{
	std::ofstream out(path);
	if (!out)
		throw std::runtime_error("Cannot write target return audit: " + path);
	out << "target,side,radial_index,primary_source_stratum,generation_bin,"
		   "events,incident_flux_s-1,mean_flight_distance_m,mean_flight_time_s\n";
	out << std::scientific << std::setprecision(12);
	for (int target = 0; target < TargetCount(); ++target)
		for (std::size_t source = 0;
			 source < static_cast<std::size_t>(SourceStratum::Count); ++source)
			for (int generation = 0;
				 generation < TargetReturnGenerationBins; ++generation)
			{
				const std::size_t index =
					(static_cast<std::size_t>(target) *
						 static_cast<std::size_t>(SourceStratum::Count) + source) *
						static_cast<std::size_t>(TargetReturnGenerationBins) +
					static_cast<std::size_t>(generation);
				const TargetReturnAudit &audit = targetReturnAudit_[index];
				const double inverse_weight = audit.represented_weight > 0.
					? 1. / audit.represented_weight : 0.;
				out << target << ','
					<< TargetSideName(target) << ','
					<< TargetLocalIndex(static_cast<int>(target)) << ','
					<< sourceStratumName(static_cast<SourceStratum>(source)) << ','
					<< (generation == TargetReturnGenerationBins - 1
							? std::to_string(generation) + "+"
							: std::to_string(generation))
					<< ',' << audit.events << ',' << audit.represented_weight << ','
					<< audit.flight_distance_weighted * inverse_weight << ','
					<< audit.flight_time_weighted * inverse_weight << '\n';
			}
}

void Particle::OutTargetEro(int fate)
{
	string filename = Outputpath + fatename(fate) + "TargetEro.h5";
	std::cout << filename << endl;
	H5File file(filename, H5F_ACC_TRUNC);
	hsize_t dimsf1[3], dimsf2[1]; /* dataset dimensions */
	dimsf1[2] = N_radial;
	dimsf1[1] = N_poloidal;
	if (fate == 1)
	{
		dimsf1[0] = CXtoTarget_.begin()->num_wall();
		dimsf2[0] = CXtoTarget_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		std::cout << CXtoTarget_.size() << endl;
		for (int i = 0; i < CXtoTarget_.size(); i++)
		{
			string groupname = "/" + sourcename(CXtoTarget_[i].CollSource());
			std::cout << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoTarget_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoTarget_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoTarget_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoTarget_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == 4)
	{
		dimsf1[0] = RectoTarget_.begin()->num_wall();
		dimsf2[0] = RectoTarget_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int i = 0; i < RectoTarget_.size(); i++)
		{
			string groupname = "/" + sourcename(RectoTarget_[i].CollSource());
			std::cout << RectoTarget_[i].CollSource() << '\t' << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoTarget_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoTarget_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoTarget_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoTarget_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == -1)
	{
		dimsf1[0] = AlltoTarget_.begin()->num_wall();
		dimsf2[0] = AlltoTarget_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoTarget_.begin()->N(m, j, k);
		DataSet dataset1 = file.createDataSet("n", PredType::NATIVE_DOUBLE, dataspace1);
		dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoTarget_.begin()->T(m, j, k);
		DataSet dataset2 = file.createDataSet("T", PredType::NATIVE_DOUBLE, dataspace1);
		dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoTarget_.begin()->All_PartoWall[m];
		DataSet dataset3 = file.createDataSet("n_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoTarget_.begin()->T_all(m);
		DataSet dataset4 = file.createDataSet("T_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
	}
}

void Particle::AddPlasmaBoundaryEro(int num_Ero_wall)
{
	AlltoPlasmaBoundary_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	if (fate_[0] == 1) //"CX"
	{
		if (CXtoPlasmaBoundary_.begin()->CollSource() == 0)
		{
			CXtoPlasmaBoundary_.begin()->setCollSource(sourcePar_[0]);
			CXtoPlasmaBoundary_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		for (int i = 0; i < CXtoPlasmaBoundary_.size(); i++)
		{
			if (sourcePar_[0] == CXtoPlasmaBoundary_[i].CollSource())
			{
				CXtoPlasmaBoundary_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
				return;
			}
		}
		CXtoPlasmaBoundary_.push_back(WallEro());
		CXtoPlasmaBoundary_.back().WallEroInit(CXtoPlasmaBoundary_.begin()->num_wall(), CXtoPlasmaBoundary_.begin()->N_p(), CXtoPlasmaBoundary_.begin()->N_r());
		CXtoPlasmaBoundary_.back().setCollSource(sourcePar_[0]);
		CXtoPlasmaBoundary_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	}
	if (fate_[0] == 4) //"rec"
	{
		if (RectoPlasmaBoundary_.begin()->CollSource() == 0)
		{
			RectoPlasmaBoundary_.begin()->setCollSource(sourcePar_[0]);
			RectoPlasmaBoundary_.begin()->AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
			return;
		}
		for (int i = 0; i < RectoPlasmaBoundary_.size(); i++)
		{
			if (sourcePar_[0] == RectoPlasmaBoundary_[i].CollSource())
			{
				RectoPlasmaBoundary_[i].AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
				return;
			}
		}
		RectoPlasmaBoundary_.push_back(WallEro());
		RectoPlasmaBoundary_.back().WallEroInit(RectoPlasmaBoundary_.begin()->num_wall(), RectoPlasmaBoundary_.begin()->N_p(), RectoPlasmaBoundary_.begin()->N_r());
		RectoPlasmaBoundary_.back().setCollSource(sourcePar_[0]);
		RectoPlasmaBoundary_.back().AddPar(num_Ero_wall, Weight_ * NumPar_now, Tn_, fate_[0], sourceGrid_);
	}
}

void Particle::OutPlasmaBoundaryEro(int fate)
{
	string filename = Outputpath + fatename(fate) + "PlasmaBoundaryEro.h5";
	std::cout << filename << endl;
	H5File file(filename, H5F_ACC_TRUNC);
	hsize_t dimsf1[3], dimsf2[1]; /* dataset dimensions */
	dimsf1[2] = N_radial;
	dimsf1[1] = N_poloidal;
	if (fate == 1)
	{
		dimsf1[0] = CXtoPlasmaBoundary_.begin()->num_wall();
		dimsf2[0] = CXtoPlasmaBoundary_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		std::cout << CXtoPlasmaBoundary_.size() << endl;
		for (int i = 0; i < CXtoPlasmaBoundary_.size(); i++)
		{
			string groupname = "/" + sourcename(CXtoPlasmaBoundary_[i].CollSource());
			std::cout << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoPlasmaBoundary_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = CXtoPlasmaBoundary_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoPlasmaBoundary_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = CXtoPlasmaBoundary_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == 4)
	{
		dimsf1[0] = RectoPlasmaBoundary_.begin()->num_wall();
		dimsf2[0] = RectoPlasmaBoundary_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int i = 0; i < RectoPlasmaBoundary_.size(); i++)
		{
			string groupname = "/" + sourcename(RectoPlasmaBoundary_[i].CollSource());
			std::cout << RectoPlasmaBoundary_[i].CollSource() << '\t' << groupname << endl;
			Group group = file.createGroup(groupname);

			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoPlasmaBoundary_[i].N(m, j, k);
			DataSet dataset1 = file.createDataSet(groupname + "/n", PredType::NATIVE_DOUBLE, dataspace1);
			dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				for (int j = 0; j < dimsf1[1]; j++)
					for (int k = 0; k < dimsf1[2]; k++)
						data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = RectoPlasmaBoundary_[i].T(m, j, k);
			DataSet dataset2 = file.createDataSet(groupname + "/T", PredType::NATIVE_DOUBLE, dataspace1);
			dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoPlasmaBoundary_[i].All_PartoWall[m];
			DataSet dataset3 = file.createDataSet(groupname + "/n_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
			for (int m = 0; m < dimsf1[0]; m++)
				data2[m] = RectoPlasmaBoundary_[i].T_all(m);
			DataSet dataset4 = file.createDataSet(groupname + "/T_all", PredType::NATIVE_DOUBLE, dataspace2);
			dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
		}
	}
	else if (fate == -1)
	{
		dimsf1[0] = AlltoPlasmaBoundary_.begin()->num_wall();
		dimsf2[0] = AlltoPlasmaBoundary_.begin()->num_wall();
		std::vector<double> data1(dimsf1[0] * dimsf1[1] * dimsf1[2]);
		std::vector<double> data2(dimsf2[0]);
		DataSpace dataspace1(3, dimsf1);
		DataSpace dataspace2(1, dimsf2);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoPlasmaBoundary_.begin()->N(m, j, k);
		DataSet dataset1 = file.createDataSet("n", PredType::NATIVE_DOUBLE, dataspace1);
		dataset1.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			for (int j = 0; j < dimsf1[1]; j++)
				for (int k = 0; k < dimsf1[2]; k++)
					data1[m * dimsf1[1] * dimsf1[2] + j * dimsf1[2] + k] = AlltoPlasmaBoundary_.begin()->T(m, j, k);
		DataSet dataset2 = file.createDataSet("T", PredType::NATIVE_DOUBLE, dataspace1);
		dataset2.write(data1.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoPlasmaBoundary_.begin()->All_PartoWall[m];
		DataSet dataset3 = file.createDataSet("n_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset3.write(data2.data(), PredType::NATIVE_DOUBLE);
		for (int m = 0; m < dimsf1[0]; m++)
			data2[m] = AlltoPlasmaBoundary_.begin()->T_all(m);
		DataSet dataset4 = file.createDataSet("T_all", PredType::NATIVE_DOUBLE, dataspace2);
		dataset4.write(data2.data(), PredType::NATIVE_DOUBLE);
	}
}

double Particle::CalAngle(int num_wall)
{
	// std::cout << V_[0] << '\t' << V_[1] << '\t' << V_[2] << endl;
	// std::cout << num_wall << '\t' << cosang[num_wall] << '\t' << sinang[num_wall] << endl;
	// std::cout << 180 / pi * acos(abs(V_[0] * sinang[num_wall] - V_[1] * cosang[num_wall]) / sqrt((Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])))) << endl;
	if (MeshMode == 1)
	{
		const double speed = sqrt(
			Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
		if (speed <= 0.0)
			return 0.0;
		double cosine = 0.0;
		if (InterscePoint[0][4] == 11)
			cosine = abs(V_[0] * Grid4.Wall_.Sin_Wall(num_wall) -
						 V_[1] * Grid4.Wall_.Cos_Wall(num_wall)) /
					 speed;
		else if (InterscePoint[0][4] == 1)
			cosine = abs(V_[0] * Grid1.Sin_target(num_wall) -
						 V_[1] * Grid1.Cos_target(num_wall)) /
					 speed;
		else
			throw std::logic_error("angle calculation of reflect have some problem in Calangle()");
		return 180 / pi * acos(std::max(0.0, std::min(1.0, cosine)));
	}
	else if (MeshMode == 3)
	{
		const double speed = sqrt(
			Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
		if (speed <= 0.0)
			return 0.0;
		if (InterscePoint[0][4] == 11)
			return 180 / pi * acos(std::max(0.0, std::min(1.0, abs(V_[0] * Grid4.Wall_.Sin_Wall(num_wall) - V_[1] * Grid4.Wall_.Cos_Wall(num_wall)) / speed)));
		else if (InterscePoint[0][4] == 1)
			return 180 / pi * acos(std::max(0.0, std::min(1.0, abs(V_[0] * Grid4.Sin_Target(num_wall) - V_[1] * Grid4.Cos_Target(num_wall)) / speed)));
		else
			throw std::logic_error("angle calculation of reflect have some problem in Calangle()");
	}
	else
		throw std::logic_error("angle calculation of reflect have some problem in Calangle()");
}

double Particle::CalAngle(double Sin, double Cos)
{
	// std::cout << V_[0] << '\t' << V_[1] << '\t' << V_[2] << endl;
	// std::cout << num_wall << '\t' << cosang[num_wall] << '\t' << sinang[num_wall] << endl;
	// std::cout << 180 / pi * acos(abs(V_[0] * sinang[num_wall] - V_[1] * cosang[num_wall]) / sqrt((Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2])))) << endl;
	const double speed = sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	if (speed <= 0.0)
		return 0.0;
	const double cosine = std::max(
		0.0, std::min(1.0, abs(V_[0] * Sin - V_[1] * Cos) / speed));
	return 180 / pi * acos(cosine);
}

int Particle::MaxCharge() { return MaxCharge_; }

void Particle::SetCharge(int i) { Charge_ = i; }

double Particle::mass() { return mass_; }

double Particle::V_Charge(int i) { return V_Charge_[i]; }

double Particle::V_Grid(int i, int j, int k, int m)
{
	return V_Grid_[i][j][k][m];
}
double Particle::V_Grid_Tri(int i, int k, int m)
{
	return Tri_V_Grid_[i][k][m];
}
double Particle::V_D_1(int i, int j, int k, int m)
{
	return V_D_1_[i][j][k][m];
}
double Particle::V_Grid_CX_Ion_Af(int i, int j, int k, int m)
{
	return V_Grid_CX_Ion_Af_[i][j][k][m];
}
double Particle::V_Grid_CX_Ion_Be(int i, int j, int k, int m)
{
	return V_Grid_CX_Ion_Be_[i][j][k][m];
}
double Particle::V_Grid_CX_Neu_Af(int i, int j, int k, int m)
{
	return V_Grid_CX_Neu_Af_[i][j][k][m];
}
double Particle::V_Grid_CX_Neu_Be(int i, int j, int k, int m)
{
	return V_Grid_CX_Neu_Be_[i][j][k][m];
}

int Particle::Zone() { return Zone_; }

/*int Particle::Zone_new()
{
	return Zone_new_;
}*/

int Particle::Charge() { return Charge_; }

double Particle::Tn() { return Tn_; }

double Particle::Tn_Tri(int i, int k) { return Tri_T_[i][k]; }

int Particle::IfColl()
{
	return IfColl_;
}

int Particle::IfFlightOut()
{
	return IfFlightOut_;
}

void Particle::SetIfFlightOut(int i)
{
	IfFlightOut_ = i;
}

double Particle::n(int i, int j, int k) { return n_[i][j][k]; }

double Particle::n_Tri(int i, int k) { return Tri_n_[i][k]; }

double Particle::T_n(int i, int j, int k)
{
	return T_[i][j][k];
}

double Particle::Gamma()
{
	return Weight_ * NumPar_now;
}

double Particle::DiagnosticWeight() const
{
	return diagnosticEventWeight();
}

void Particle::SetRecycledHistoryWeight(double represented_particles)
{
	NumPar_Target_ = std::max(0., represented_particles);
	Weight_Target_ = NumPar_Target_ > 0. ? 1. : 0.;
}

double Particle::Weight_Target() { return Weight_Target_; }

double Particle::NumPar_Target() { return NumPar_Target_; }

double Particle::NumPar_Grid() { return numPar_flight > 0 ? NumPar_sum_Grid_ / (double)numPar_flight : 0.; }

double Particle::Weight() { return Weight_; }

int Particle::ChargeTag() { return ChargeTag_; }

void Particle::SetWeight(double w) { Weight_ = w; }

void Particle::SetsourceWall(double *sourceWall)
{
	for (int i = 0; i < 4; i++)
		sourceWall_[i] = sourceWall[i];
}

void Particle::SetTn(double T) { Tn_ = T; }

void Particle::SetZone(int zone)
{
	Zone_ = zone;
}

void Particle::SetX(int i, double X) { X_[i] = X; }

void Particle::SetV(int i, double V) { V_[i] = V; }

void Particle::SetX_new(int i, double X) { X_new_[i] = X; }

void Particle::setname(string particle_name) { name_ = particle_name; }

void Particle::SetChargeTag(int i) { ChargeTag_ = i; }

SourceStratum Particle::sourceStratum() const { return source_stratum_; }

SourceStratum Particle::primarySourceStratum() const
{
	return primary_source_stratum_;
}

void Particle::setSourceStratum(SourceStratum source)
{
	source_stratum_ = source;
	primary_source_stratum_ = source;
}

void Particle::BeginPrimaryHistory(std::uint64_t history_id)
{
	primary_history_id_ = history_id;
	primary_species_ = Index_;
	has_last_cx_ = false;
	last_cx_pending_ = false;
	last_cx_source_ = 0;
	last_cx_triangle_ = -1;
	last_cx_b2_i_ = -1;
	last_cx_b2_j_ = -1;
	last_cx_r_ = 0.;
	last_cx_z_ = 0.;
	last_cx_energy_before_eV_ = 0.;
	last_cx_energy_after_eV_ = 0.;
	last_cx_local_ni_m3_ = 0.;
	last_cx_local_Ti_eV_ = 0.;
	last_cx_pitch_bin_ = -1;
	last_cx_poloidal_angle_bin_ = -1;
	last_cx_poloidal_fraction_bin_ = -1;
	path_length_from_last_cx_m_ = 0.;
	ionization_optical_depth_from_last_cx_ = 0.;
	cx_count_ = 0;
	atom_cx_count_ = 0;
	cx_fate_pending_ = false;
	high_energy_cx_fate_pending_ = false;
	subsequent_cx_transition_pending_ = false;
	subsequent_cx_previous_birth_triangle_ = -1;
	subsequent_cx_previous_birth_energy_bin_ = -1;
	subsequent_cx_previous_source_ = 0;
	subsequent_cx_fate_triangle_ = -1;
	subsequent_cx_pre_energy_eV_ = 0.;
	for (double &component : subsequent_cx_pre_velocity_)
		component = 0.;
	subsequent_cx_represented_weight_ = 0.;
	collision_incoming_state_valid_ = false;
	collision_incoming_energy_eV_ = 0.;
	for (double &component : collision_incoming_velocity_)
		component = 0.;
	charged_intermediate_since_last_cx_ = false;
	neutral_neutral_collisions_since_last_cx_ = 0;
	neutral_D_collisions_since_last_cx_ = 0;
	neutral_D2_collisions_since_last_cx_ = 0;
	neutral_neutral_energy_change_since_last_cx_eV_ = 0.;
	neutral_neutral_abs_energy_change_since_last_cx_eV_ = 0.;
	reflection_generation_at_last_cx_ = -1;
}

void Particle::BeginCxHistory(
	std::uint64_t history_id, SourceStratum primary_source,
	int primary_species)
{
	if (WallH5Level < 2)
		return;
	if (this != &D)
		throw std::logic_error("CX history statistics must be owned by D");
	if (history_id == 0)
		throw std::invalid_argument("CX history requires a nonzero ID");
	if (cxHistoryActive_)
		throw std::logic_error(
			"Cannot begin a CX history before ending the active history");
	cxHistoryActive_ = true;
	cxActiveHistoryId_ = history_id;
	cxActiveHistorySamplingStratum_ =
		primary_species * CxSamplingSourceStride +
		static_cast<int>(primary_source);
	cxActiveHistoryBirthScores_.clear();
	cxActiveHistoryFateScores_.clear();
	cxActiveHistoryDirectionBirthScores_.clear();
	cxActiveHistoryDirectionFateScores_.clear();
}

void Particle::EndCxHistory()
{
	if (WallH5Level < 2)
		return;
	if (this != &D)
		throw std::logic_error("CX history statistics must be owned by D");
	if (!cxHistoryActive_)
		throw std::logic_error("No active CX history to end");

	using SummaryKey = std::pair<int, int>;
	using SummaryFateKey = std::tuple<int, int, std::size_t>;
	using DirectionSummaryKey = std::tuple<int, int, int, int>;
	using DirectionSummaryFateKey =
		std::tuple<int, int, int, int, std::size_t>;
	std::map<SummaryKey, double> birth_scores;
	std::map<SummaryFateKey, double> fate_scores;
	std::map<DirectionSummaryKey, double> direction_birth_scores;
	std::map<DirectionSummaryFateKey, double> direction_fate_scores;
	for (const auto &[key, score] : cxActiveHistoryBirthScores_)
		for (const int source : {-1, key.first})
			birth_scores[{source, key.second}] += score;
	for (const auto &[key, score] : cxActiveHistoryFateScores_)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const std::size_t fate = std::get<2>(key);
		for (const int aggregate_source : {-1, source})
			fate_scores[
				{aggregate_source, energy_bin, fate}] += score;
	}
	for (const auto &[key, score] :
		 cxActiveHistoryDirectionBirthScores_)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const int metric = std::get<2>(key);
		const int direction_bin = std::get<3>(key);
		for (const int aggregate_source : {-1, source})
			direction_birth_scores[{
				aggregate_source, energy_bin, metric,
				direction_bin}] += score;
	}
	for (const auto &[key, score] :
		 cxActiveHistoryDirectionFateScores_)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const int metric = std::get<2>(key);
		const int direction_bin = std::get<3>(key);
		const std::size_t fate = std::get<4>(key);
		for (const int aggregate_source : {-1, source})
			direction_fate_scores[{
				aggregate_source, energy_bin, metric,
				direction_bin, fate}] += score;
	}

	const std::size_t unresolved_fate = HighEnergyCxFateCount;
	for (const auto &[key, birth_score] : birth_scores)
	{
		double resolved_score = 0.;
		for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
			resolved_score += fate_scores[
				{key.first, key.second, fate}];
		const double tolerance =
			HighEnergyCxFateBalanceRelativeTolerance *
			std::max({1., std::abs(birth_score),
					  std::abs(resolved_score)});
		if (!K_WeightWindow && resolved_score > birth_score + tolerance)
			throw std::runtime_error(
				"Per-history CX first-fate score exceeds birth score");
		const double residual = birth_score - resolved_score;
		const double unresolved_score =
			residual > tolerance ? residual : 0.;
		if (unresolved_score > 0.)
			fate_scores[
				{key.first, key.second, unresolved_fate}] +=
				unresolved_score;
	}
	for (const auto &[key, birth_score] : direction_birth_scores)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const int metric = std::get<2>(key);
		const int direction_bin = std::get<3>(key);
		double resolved_score = 0.;
		for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
			resolved_score += direction_fate_scores[{
				source, energy_bin, metric, direction_bin, fate}];
		const double tolerance =
			HighEnergyCxFateBalanceRelativeTolerance *
			std::max({1., std::abs(birth_score),
					  std::abs(resolved_score)});
		if (!K_WeightWindow && resolved_score > birth_score + tolerance)
			throw std::runtime_error(
				"Per-history direction-resolved CX fate exceeds birth score");
		const double residual = birth_score - resolved_score;
		const double unresolved_score =
			residual > tolerance ? residual : 0.;
		if (unresolved_score > 0.)
			direction_fate_scores[{
				source, energy_bin, metric, direction_bin,
				unresolved_fate}] += unresolved_score;
	}

	++cxHistoryCountBySamplingStratum_[
		cxActiveHistorySamplingStratum_];
	for (const auto &[key, score] : birth_scores)
	{
		CxHistoryScoreMoments &moments =
			cxBirthHistoryMoments_[{
				key.first, key.second,
				cxActiveHistorySamplingStratum_}];
		if (score != 0.)
			++moments.nonzero_histories;
		moments.sum += score;
		moments.sum_sq += score * score;
	}
	for (const auto &[key, score] : fate_scores)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const std::size_t fate = std::get<2>(key);
		const double birth_score =
			birth_scores[{source, energy_bin}];
		CxHistoryFateMoments &moments =
			cxFateHistoryMoments_[{{
				source, energy_bin,
				cxActiveHistorySamplingStratum_}, fate}];
		if (score != 0.)
			++moments.score.nonzero_histories;
		moments.score.sum += score;
		moments.score.sum_sq += score * score;
		moments.birth_fate_cross_sum += birth_score * score;
	}
	for (const auto &[key, score] : direction_birth_scores)
	{
		CxHistoryScoreMoments &moments =
			cxDirectionBirthHistoryMoments_[{
				std::get<0>(key), std::get<1>(key),
				std::get<2>(key), std::get<3>(key),
				cxActiveHistorySamplingStratum_}];
		if (score != 0.)
			++moments.nonzero_histories;
		moments.sum += score;
		moments.sum_sq += score * score;
	}
	for (const auto &[key, score] : direction_fate_scores)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const int metric = std::get<2>(key);
		const int direction_bin = std::get<3>(key);
		const std::size_t fate = std::get<4>(key);
		const double birth_score = direction_birth_scores[{
			source, energy_bin, metric, direction_bin}];
		CxHistoryFateMoments &moments =
			cxDirectionFateHistoryMoments_[{{
				source, energy_bin, metric, direction_bin,
				cxActiveHistorySamplingStratum_}, fate}];
		if (score != 0.)
			++moments.score.nonzero_histories;
		moments.score.sum += score;
		moments.score.sum_sq += score * score;
		moments.birth_fate_cross_sum += birth_score * score;
	}

	cxHistoryActive_ = false;
	cxActiveHistoryId_ = 0;
	cxActiveHistorySamplingStratum_ = 0;
	cxActiveHistoryBirthScores_.clear();
	cxActiveHistoryFateScores_.clear();
	cxActiveHistoryDirectionBirthScores_.clear();
	cxActiveHistoryDirectionFateScores_.clear();
}

void Particle::recordSurfaceInteractionForLineage(
	int surface_type, int surface_index)
{
	last_reflection_surface_type_ = surface_type;
	last_reflection_surface_index_ = surface_index;
	reflection_generation_ = std::max(0, reflection_generation_ + 1);
}

void Particle::markChargedIntermediateSinceLastCx()
{
	if (has_last_cx_)
		charged_intermediate_since_last_cx_ = true;
}

void Particle::recordNeutralNeutralCollisionSinceLastCx(
	int background_species, double energy_before_eV,
	double energy_after_eV)
{
	if (!has_last_cx_)
		return;
	if (background_species != 1 && background_species != 2)
		throw std::invalid_argument(
			"Neutral-neutral lineage requires D or D2 background");
	if (!std::isfinite(energy_before_eV) || energy_before_eV < 0. ||
		!std::isfinite(energy_after_eV) || energy_after_eV < 0.)
		throw std::invalid_argument(
			"Neutral-neutral lineage requires finite kinetic energies");
	++neutral_neutral_collisions_since_last_cx_;
	if (background_species == 1)
		++neutral_D_collisions_since_last_cx_;
	else
		++neutral_D2_collisions_since_last_cx_;
	const double energy_change = energy_after_eV - energy_before_eV;
	neutral_neutral_energy_change_since_last_cx_eV_ += energy_change;
	neutral_neutral_abs_energy_change_since_last_cx_eV_ +=
		std::abs(energy_change);
}

double Particle::localIonDensityForCx(int source) const
{
	if (XY_[0] < 0 || XY_[0] >= N_poloidal ||
		XY_[1] < 0 || XY_[1] >= N_radial)
		return 0.;

	auto cell = [this](const std::vector<std::vector<double>> &field)
	{
		if (static_cast<std::size_t>(XY_[0]) >= field.size() ||
			static_cast<std::size_t>(XY_[1]) >= field[XY_[0]].size())
			return 0.;
		return field[XY_[0]][XY_[1]];
	};
	if (source == 13 || source == 14)
		return cell(n_H_1);
	if (source == 3 || source == 4)
		return cell(n_D_1);
	if (source == 15 || source == 16)
		return cell(n_T_1);
	return cell(n_H_1) + cell(n_D_1) + cell(n_T_1);
}

void Particle::recordLastCxStart(int source)
{
	const bool duplicate_product_record =
		has_last_cx_ && last_cx_source_ == source &&
		path_length_from_last_cx_m_ <= 1.e-12 &&
		std::hypot(X_[0] - last_cx_r_, X_[1] - last_cx_z_) <= 1.e-10;
	if (duplicate_product_record)
	{
		last_cx_pending_ = true;
		return;
	}

	RecordCxFate(HighEnergyCxFate::SubsequentCx);
	collision_incoming_state_valid_ = false;
	has_last_cx_ = true;
	last_cx_pending_ = true;
	charged_intermediate_since_last_cx_ = false;
	last_cx_source_ = source;
	last_cx_triangle_ = Tri_Index_;
	last_cx_b2_i_ = XY_[0];
	last_cx_b2_j_ = XY_[1];
	last_cx_r_ = X_[0];
	last_cx_z_ = X_[1];
	last_cx_energy_before_eV_ = 1.5 * Tn_;
	last_cx_energy_after_eV_ = last_cx_energy_before_eV_;
	last_cx_local_ni_m3_ =
		K_BenchmarkCore ? 0. : localIonDensityForCx(source);
	last_cx_local_Ti_eV_ =
		!K_BenchmarkCore &&
				XY_[0] >= 0 && XY_[0] < N_poloidal &&
				XY_[1] >= 0 && XY_[1] < N_radial &&
				static_cast<std::size_t>(XY_[0]) < Ti.size() &&
				static_cast<std::size_t>(XY_[1]) < Ti[XY_[0]].size()
			? Ti[XY_[0]][XY_[1]]
			: 0.;
	last_cx_pitch_bin_ = -1;
	last_cx_poloidal_angle_bin_ = -1;
	last_cx_poloidal_fraction_bin_ = -1;
	path_length_from_last_cx_m_ = 0.;
	ionization_optical_depth_from_last_cx_ = 0.;
	neutral_neutral_collisions_since_last_cx_ = 0;
	neutral_D_collisions_since_last_cx_ = 0;
	neutral_D2_collisions_since_last_cx_ = 0;
	neutral_neutral_energy_change_since_last_cx_eV_ = 0.;
	neutral_neutral_abs_energy_change_since_last_cx_eV_ = 0.;
	reflection_generation_at_last_cx_ = reflection_generation_;
	++cx_count_;
	if (this == &D && source == 3)
		++atom_cx_count_;
}

void Particle::updateLastCxDirectionBins()
{
	last_cx_pitch_bin_ = -1;
	last_cx_poloidal_angle_bin_ = -1;
	last_cx_poloidal_fraction_bin_ = -1;
	if (V_.size() < 3)
		return;

	const double speed = std::sqrt(
		Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
	const double poloidal_speed = std::hypot(V_[0], V_[1]);
	if (!(speed > 0.) || !std::isfinite(speed))
		return;

	last_cx_poloidal_fraction_bin_ = cxUnitBin(
		poloidal_speed / speed,
		static_cast<int>(CxBirthTally::PoloidalFractionBinCount));
	if (poloidal_speed > 0. && std::isfinite(poloidal_speed))
		last_cx_poloidal_angle_bin_ = cxPoloidalAngleBin(
			std::atan2(V_[1], V_[0]),
			static_cast<int>(CxBirthTally::PoloidalAngleBinCount));

	const int b2_i = last_cx_b2_i_;
	const int b2_j = last_cx_b2_j_;
	if (b2_i < 0 || b2_i >= N_poloidal ||
		b2_j < 0 || b2_j >= N_radial ||
		static_cast<std::size_t>(b2_i) >= B.size() ||
		static_cast<std::size_t>(b2_j) >= B[b2_i].size())
		return;
	const double b_norm = std::sqrt(
		Tools::sqr(B[b2_i][b2_j][0]) +
		Tools::sqr(B[b2_i][b2_j][1]) +
		Tools::sqr(B[b2_i][b2_j][2]));
	if (!(b_norm > 0.) || !std::isfinite(b_norm))
		return;
	const double pitch =
		(V_[0] * B[b2_i][b2_j][0] +
		 V_[1] * B[b2_i][b2_j][1] +
		 V_[2] * B[b2_i][b2_j][2]) /
		(speed * b_norm);
	last_cx_pitch_bin_ = cxSignedUnitBin(
		pitch, static_cast<int>(CxBirthTally::PitchBinCount));
}

void Particle::addLastCxDirectionToTally(
	CxBirthTally::DirectionHistogram &histogram,
	double represented_weight) const
{
	if (last_cx_pitch_bin_ >= 0)
	{
		++histogram.pitch_events[last_cx_pitch_bin_];
		histogram.pitch_weight[last_cx_pitch_bin_] += represented_weight;
	}
	if (last_cx_poloidal_angle_bin_ >= 0)
	{
		++histogram.poloidal_angle_events[
			last_cx_poloidal_angle_bin_];
		histogram.poloidal_angle_weight[
			last_cx_poloidal_angle_bin_] += represented_weight;
	}
	if (last_cx_poloidal_fraction_bin_ >= 0)
	{
		++histogram.poloidal_fraction_events[
			last_cx_poloidal_fraction_bin_];
		histogram.poloidal_fraction_weight[
			last_cx_poloidal_fraction_bin_] += represented_weight;
	}
}

void Particle::completeLastCx()
{
	if (!last_cx_pending_)
		return;
	last_cx_energy_after_eV_ = 1.5 * Tn_;
	last_cx_pending_ = false;
	if (K_BenchmarkCore)
	{
		if (this == &D && last_cx_triangle_ >= 0 &&
			last_cx_triangle_ < num_trimesh_)
			cxProductSourceTri_[last_cx_triangle_] +=
				diagnosticEventWeight();
		return;
	}
	updateLastCxDirectionBins();
	if (subsequent_cx_transition_pending_)
	{
		if (this != &D || subsequent_cx_previous_birth_triangle_ < 0 ||
			subsequent_cx_previous_birth_energy_bin_ < 0 ||
			subsequent_cx_fate_triangle_ < 0 ||
			!(subsequent_cx_represented_weight_ > 0.))
			throw std::logic_error(
				"Invalid pending subsequent-CX transition state");
		const double pre_speed = std::sqrt(
			Tools::sqr(subsequent_cx_pre_velocity_[0]) +
			Tools::sqr(subsequent_cx_pre_velocity_[1]) +
			Tools::sqr(subsequent_cx_pre_velocity_[2]));
		const double post_speed = std::sqrt(
			Tools::sqr(V_[0]) + Tools::sqr(V_[1]) + Tools::sqr(V_[2]));
		double turn_cosine = 0.;
		int turn_bin = -1;
		double pre_unit_velocity[3]{0., 0., 0.};
		double post_unit_velocity[3]{0., 0., 0.};
		if (pre_speed > 0. && post_speed > 0. &&
			std::isfinite(pre_speed) && std::isfinite(post_speed))
		{
			for (int component = 0; component < 3; ++component)
			{
				pre_unit_velocity[component] =
					subsequent_cx_pre_velocity_[component] / pre_speed;
				post_unit_velocity[component] = V_[component] / post_speed;
			}
			turn_cosine = std::clamp(
				(subsequent_cx_pre_velocity_[0] * V_[0] +
				 subsequent_cx_pre_velocity_[1] * V_[1] +
				 subsequent_cx_pre_velocity_[2] * V_[2]) /
					(pre_speed * post_speed),
				-1., 1.);
			turn_bin = cxSignedUnitBin(
				turn_cosine, CxSubsequentTurnBinCount);
		}
		const CxSubsequentTransitionKey transition_key{{
			subsequent_cx_previous_birth_triangle_,
			subsequent_cx_previous_birth_energy_bin_,
			subsequent_cx_previous_source_},
			subsequent_cx_fate_triangle_, last_cx_source_,
			cxBirthEnergyBin(last_cx_energy_after_eV_), turn_bin};
		CxSubsequentTransitionTally &transition =
			D.cxSubsequentTransitionTallies_[transition_key];
		++transition.events;
		transition.weight += subsequent_cx_represented_weight_;
		transition.weighted_pre_energy_eV +=
			subsequent_cx_represented_weight_ *
			subsequent_cx_pre_energy_eV_;
		transition.weighted_post_energy_eV +=
			subsequent_cx_represented_weight_ *
			last_cx_energy_after_eV_;
		transition.weighted_turn_cosine +=
			subsequent_cx_represented_weight_ * turn_cosine;
		if (turn_bin >= 0)
			for (int component = 0; component < 3; ++component)
			{
				transition.weighted_pre_unit_velocity[component] +=
					subsequent_cx_represented_weight_ *
					pre_unit_velocity[component];
				transition.weighted_post_unit_velocity[component] +=
					subsequent_cx_represented_weight_ *
					post_unit_velocity[component];
			}
		subsequent_cx_transition_pending_ = false;
		subsequent_cx_previous_birth_triangle_ = -1;
		subsequent_cx_previous_birth_energy_bin_ = -1;
		subsequent_cx_previous_source_ = 0;
		subsequent_cx_fate_triangle_ = -1;
		subsequent_cx_pre_energy_eV_ = 0.;
		for (double &component : subsequent_cx_pre_velocity_)
			component = 0.;
		subsequent_cx_represented_weight_ = 0.;
	}
	if (this == &D && last_cx_triangle_ >= 0 &&
		last_cx_triangle_ < num_trimesh_)
	{
		const double represented_weight = diagnosticEventWeight();
		cxProductSourceTri_[last_cx_triangle_] += represented_weight;
		const bool first_cx_generation = cx_count_ == 1;
		if (first_cx_generation)
			cxFirstProductSourceTri_[last_cx_triangle_] +=
				represented_weight;
		else
			cxSubsequentProductSourceTri_[last_cx_triangle_] +=
				represented_weight;
		auto &channel_source =
			cxProductSourceTriByChannel_[last_cx_source_];
		if (channel_source.empty())
			channel_source.assign(num_trimesh_, 0.0);
		channel_source[last_cx_triangle_] += represented_weight;
		cx_fate_pending_ = WallH5Level >= 2;
		if (cx_fate_pending_)
		{
			const CxBirthBinKey birth_key{
				last_cx_triangle_,
				cxBirthEnergyBin(last_cx_energy_after_eV_),
				last_cx_source_};
			CxBirthTally &birth_tally = D.cxBirthTallies_[birth_key];
			++birth_tally.events;
			birth_tally.weight += represented_weight;
			const int b2_i = last_cx_b2_i_;
			const int b2_j = last_cx_b2_j_;
			const bool valid_b2_cell =
				b2_i >= 0 && b2_i < N_poloidal &&
				b2_j >= 0 && b2_j < N_radial &&
				static_cast<std::size_t>(b2_i) < ne.size() &&
				static_cast<std::size_t>(b2_j) < ne[b2_i].size() &&
				static_cast<std::size_t>(b2_i) < Te.size() &&
				static_cast<std::size_t>(b2_j) < Te[b2_i].size() &&
				static_cast<std::size_t>(b2_i) < ua_D_1.size() &&
				static_cast<std::size_t>(b2_j) < ua_D_1[b2_i].size();
			const double local_ne =
				valid_b2_cell ? ne[b2_i][b2_j] : 0.;
			const double local_Te =
				valid_b2_cell ? Te[b2_i][b2_j] : 0.;
			const double local_parallel_flow =
				valid_b2_cell ? ua_D_1[b2_i][b2_j] : 0.;
			const double local_parallel_flow_energy =
				0.5 * Dmass * local_parallel_flow *
					local_parallel_flow / qe;
			birth_tally.weighted_local_ne +=
				represented_weight * local_ne;
			birth_tally.weighted_local_ni +=
				represented_weight * last_cx_local_ni_m3_;
			birth_tally.weighted_local_Te +=
				represented_weight * local_Te;
			birth_tally.weighted_local_Ti +=
				represented_weight * last_cx_local_Ti_eV_;
			birth_tally.weighted_local_ion_parallel_flow_energy +=
				represented_weight * local_parallel_flow_energy;
			addLastCxDirectionToTally(
				birth_tally.direction, represented_weight);
			if (!D.cxHistoryActive_)
				throw std::logic_error(
					"Level-2 CX birth recorded outside a primary history");
			D.cxActiveHistoryBirthScores_[{
				last_cx_source_, birth_key.energy_bin}] +=
				represented_weight;
			auto add_direction_birth_scores = [&](int energy_bin)
			{
				if (last_cx_pitch_bin_ >= 0)
					D.cxActiveHistoryDirectionBirthScores_[{
						last_cx_source_, energy_bin,
						CxBirthTally::DirectionMetricPitch,
						last_cx_pitch_bin_}] += represented_weight;
				if (last_cx_poloidal_angle_bin_ >= 0)
					D.cxActiveHistoryDirectionBirthScores_[{
						last_cx_source_, energy_bin,
						CxBirthTally::DirectionMetricPoloidalAngle,
						last_cx_poloidal_angle_bin_}] +=
						represented_weight;
				if (last_cx_poloidal_fraction_bin_ >= 0)
					D.cxActiveHistoryDirectionBirthScores_[{
						last_cx_source_, energy_bin,
						CxBirthTally::DirectionMetricPoloidalFraction,
						last_cx_poloidal_fraction_bin_}] +=
						represented_weight;
			};
			add_direction_birth_scores(birth_key.energy_bin);
			if (last_cx_energy_after_eV_ >= MCHighEnergyThresholdEV)
				add_direction_birth_scores(
					CxBirthTally::HighEnergyAggregateBin);
		}
		if (last_cx_energy_after_eV_ >= MCHighEnergyThresholdEV)
		{
			high_energy_cx_fate_pending_ = true;
			cxHighEnergyProductSourceTri_[last_cx_triangle_] +=
				represented_weight;
			if (first_cx_generation)
				cxFirstHighEnergyProductSourceTri_[last_cx_triangle_] +=
					represented_weight;
			else
				cxSubsequentHighEnergyProductSourceTri_[last_cx_triangle_] +=
					represented_weight;
			auto &channel_high_source =
				cxHighEnergyProductSourceTriByChannel_[last_cx_source_];
			if (channel_high_source.empty())
				channel_high_source.assign(num_trimesh_, 0.0);
			channel_high_source[last_cx_triangle_] += represented_weight;
		}
		else
			high_energy_cx_fate_pending_ = false;
	}
}

void Particle::RecordCxFate(HighEnergyCxFate fate)
{
	const std::size_t fate_index = static_cast<std::size_t>(fate);
	if (fate_index >= HighEnergyCxFateCount)
		throw std::invalid_argument("Invalid CX first fate");
	if (K_BenchmarkCore)
		return;

	const double represented_weight = diagnosticEventWeight();
	if (cx_fate_pending_)
	{
		const CxBirthFateKey fate_key{{
			last_cx_triangle_,
			cxBirthEnergyBin(last_cx_energy_after_eV_),
			last_cx_source_}, fate_index};
		CxFateTally &fate_tally = D.cxBirthFateTallies_[fate_key];
		++fate_tally.events;
		fate_tally.weight += represented_weight;
		const bool volume_first_fate =
			fate == HighEnergyCxFate::SubsequentCx ||
			fate == HighEnergyCxFate::Ionization;
		const double energy_before_fate_eV =
			fate == HighEnergyCxFate::SubsequentCx &&
					collision_incoming_state_valid_
				? collision_incoming_energy_eV_
				: 1.5 * Tn_;
		if (volume_first_fate)
		{
			if (Tri_Index_ < 0 || Tri_Index_ >= num_trimesh_)
				throw std::logic_error(
					"Volume CX first fate lacks a valid triangle");
			const CxBirthFateLocationKey location_key{
				fate_key.birth, Tri_Index_, fate_index};
			CxFateLocationTally &location =
				D.cxBirthFateLocationTallies_[location_key];
			++location.events;
			location.weight += represented_weight;
			location.weighted_path_length_m +=
				represented_weight * path_length_from_last_cx_m_;
			location.weighted_energy_before_fate_eV +=
				represented_weight * energy_before_fate_eV;
		}
		if (fate == HighEnergyCxFate::SubsequentCx && this == &D)
		{
			if (!collision_incoming_state_valid_)
				throw std::logic_error(
					"Subsequent CX lacks an incoming collision state");
			if (subsequent_cx_transition_pending_)
				throw std::logic_error(
					"Overlapping subsequent-CX transition states");
			subsequent_cx_transition_pending_ = true;
			subsequent_cx_previous_birth_triangle_ =
				fate_key.birth.triangle;
			subsequent_cx_previous_birth_energy_bin_ =
				fate_key.birth.energy_bin;
			subsequent_cx_previous_source_ = fate_key.birth.source;
			subsequent_cx_fate_triangle_ = Tri_Index_;
			subsequent_cx_pre_energy_eV_ = collision_incoming_energy_eV_;
			for (int component = 0; component < 3; ++component)
				subsequent_cx_pre_velocity_[component] =
					collision_incoming_velocity_[component];
			subsequent_cx_represented_weight_ = represented_weight;
		}
		if (neutral_neutral_collisions_since_last_cx_ > 0)
		{
			++fate_tally.neutral_neutral_any_events;
			fate_tally.neutral_neutral_any_weight += represented_weight;
		}
		fate_tally.weighted_neutral_neutral_collision_count +=
			represented_weight *
			static_cast<double>(
				neutral_neutral_collisions_since_last_cx_);
		fate_tally.weighted_neutral_D_collision_count +=
			represented_weight *
			static_cast<double>(neutral_D_collisions_since_last_cx_);
		fate_tally.weighted_neutral_D2_collision_count +=
			represented_weight *
			static_cast<double>(neutral_D2_collisions_since_last_cx_);
		fate_tally.weighted_neutral_neutral_energy_change_eV +=
			represented_weight *
			neutral_neutral_energy_change_since_last_cx_eV_;
		fate_tally.weighted_neutral_neutral_abs_energy_change_eV +=
			represented_weight *
			neutral_neutral_abs_energy_change_since_last_cx_eV_;
		addLastCxDirectionToTally(
			fate_tally.direction, represented_weight);
		if (!D.cxHistoryActive_)
			throw std::logic_error(
				"Level-2 CX fate recorded outside a primary history");
		D.cxActiveHistoryFateScores_[{
			last_cx_source_, fate_key.birth.energy_bin,
			fate_index}] += represented_weight;
		auto add_direction_fate_scores = [&](int energy_bin)
		{
			if (last_cx_pitch_bin_ >= 0)
				D.cxActiveHistoryDirectionFateScores_[{
					last_cx_source_, energy_bin,
					CxBirthTally::DirectionMetricPitch,
					last_cx_pitch_bin_, fate_index}] +=
					represented_weight;
			if (last_cx_poloidal_angle_bin_ >= 0)
				D.cxActiveHistoryDirectionFateScores_[{
					last_cx_source_, energy_bin,
					CxBirthTally::DirectionMetricPoloidalAngle,
					last_cx_poloidal_angle_bin_, fate_index}] +=
					represented_weight;
			if (last_cx_poloidal_fraction_bin_ >= 0)
				D.cxActiveHistoryDirectionFateScores_[{
					last_cx_source_, energy_bin,
					CxBirthTally::DirectionMetricPoloidalFraction,
					last_cx_poloidal_fraction_bin_, fate_index}] +=
					represented_weight;
		};
		add_direction_fate_scores(fate_key.birth.energy_bin);
		if (last_cx_energy_after_eV_ >= MCHighEnergyThresholdEV)
			add_direction_fate_scores(
				CxBirthTally::HighEnergyAggregateBin);
		cx_fate_pending_ = false;
	}

	if (!high_energy_cx_fate_pending_)
		return;
	++D.highEnergyCxFateEvents_[fate_index];
	D.highEnergyCxFateWeight_[fate_index] += represented_weight;
	++D.highEnergyCxFateEventsByChannel_[last_cx_source_][fate_index];
	D.highEnergyCxFateWeightByChannel_[last_cx_source_][fate_index] +=
		represented_weight;
	high_energy_cx_fate_pending_ = false;
}

double Particle::centeredCxHistorySum(
	double sum, double sum_sq, unsigned long long count,
	const char *label)
{
	if (count == 0)
		throw std::invalid_argument(
			"CX history centered sum requires a nonzero count");
	const double centered =
		sum_sq - sum * sum / static_cast<double>(count);
	const double tolerance = 1.e-12 * std::max(
		{1., std::abs(sum_sq),
		 std::abs(sum * sum / static_cast<double>(count))});
	if (centered < -tolerance)
		throw std::runtime_error(
			string("Negative CX history centered sum for ") + label);
	return std::max(0., centered);
}

void Particle::accumulateCxHistoryScoreMoments(
	CxCombinedHistoryMoments &combined,
	unsigned long long history_count,
	const CxHistoryScoreMoments &moments,
	const char *label)
{
	combined.history_count += history_count;
	combined.nonzero_histories += moments.nonzero_histories;
	combined.sum += moments.sum;
	combined.sum_sq += moments.sum_sq;
	if (history_count < 2)
	{
		combined.valid = false;
		return;
	}
	combined.variance_of_sum +=
		static_cast<double>(history_count) *
		centeredCxHistorySum(
			moments.sum, moments.sum_sq, history_count, label) /
		static_cast<double>(history_count - 1);
}

void Particle::accumulateCxHistoryFateMoments(
	CxCombinedFateHistoryMoments &combined,
	unsigned long long history_count,
	const CxHistoryScoreMoments &birth_moments,
	const CxHistoryFateMoments &fate_moments,
	const char *label)
{
	accumulateCxHistoryScoreMoments(
		combined.score, history_count, fate_moments.score, label);
	combined.birth_fate_cross_sum +=
		fate_moments.birth_fate_cross_sum;
	if (history_count < 2)
		return;
	const double centered_cross =
		fate_moments.birth_fate_cross_sum -
		birth_moments.sum * fate_moments.score.sum /
			static_cast<double>(history_count);
	combined.covariance_of_sums +=
		static_cast<double>(history_count) * centered_cross /
		static_cast<double>(history_count - 1);
}

double Particle::cxFateFractionVariance(
	const CxCombinedHistoryMoments &birth,
	const CxCombinedFateHistoryMoments &fate,
	double denominator, double fraction,
	const char *label)
{
	if (!(denominator > 0.) || !std::isfinite(denominator) ||
		!std::isfinite(fraction))
		throw std::invalid_argument(
			"CX fate-fraction variance requires a finite denominator");
	double variance =
		(fate.score.variance_of_sum +
		 fraction * fraction * birth.variance_of_sum -
		 2. * fraction * fate.covariance_of_sums) /
		(denominator * denominator);
	const double tolerance = 1.e-12 * std::max(
		{1., std::abs(
			 fate.score.variance_of_sum /
			 (denominator * denominator)),
		 std::abs(variance)});
	if (variance < -tolerance)
		throw std::runtime_error(
			string("Negative CX fate-fraction variance for ") + label);
	return std::max(0., variance);
}

void Particle::WriteCxProductSourceTri(
	const string &output_path) const
{
	if (this != &D || num_trimesh_ <= 0)
		return;
	std::ofstream output(
		output_path + "Sn_CX_D_product_all_Tri");
	if (!output)
		throw std::runtime_error(
			"Cannot write aggregate D CX product source tally");
	output << std::scientific << std::setprecision(12);
	for (int triangle = 0; triangle < num_trimesh_; ++triangle)
		output << cxProductSourceTri_[triangle] << '\n';
}

void Particle::WriteCxEnergyResolvedSourceTri(
	const string &output_path) const
{
	if (this != &D || num_trimesh_ <= 0)
		return;
	std::ofstream all_source(
		output_path + "Sn_CX_D_product_all_Tri");
	std::ofstream high_source(
		output_path + "Sn_CX_D_product_highE_Tri");
	std::ofstream first_source(
		output_path + "Sn_CX_D_product_first_Tri");
	std::ofstream subsequent_source(
		output_path + "Sn_CX_D_product_subsequent_Tri");
	std::ofstream first_high_source(
		output_path + "Sn_CX_D_product_first_highE_Tri");
	std::ofstream subsequent_high_source(
		output_path + "Sn_CX_D_product_subsequent_highE_Tri");
	std::ofstream metadata(
		output_path + "Sn_CX_D_product_meta.txt");
	std::ofstream by_channel(
		output_path + "Sn_CX_D_product_by_channel_Tri.csv");
	std::ofstream high_fate(
		output_path + "CX_D_high_energy_fate_summary.csv");
	std::ofstream energy_fate(
		output_path + "CX_D_birth_energy_first_fate_summary.csv");
	std::ofstream direction_fate(
		output_path + "CX_D_birth_direction_first_fate_summary.csv");
	std::ofstream energy_fate_by_triangle(
		output_path + "CX_D_birth_energy_first_fate_by_triangle.csv");
	std::ofstream first_fate_location(
		output_path +
		"CX_D_birth_energy_first_fate_location_by_triangle.csv");
	std::ofstream subsequent_cx_transition(
		output_path + "CX_D_subsequent_CX_transition.csv");
	std::ofstream history_sampling(
		output_path + "CX_D_history_sampling_summary.csv");
	if (!all_source || !high_source || !first_source ||
		!subsequent_source || !first_high_source ||
		!subsequent_high_source || !metadata || !by_channel ||
		!high_fate || !energy_fate || !direction_fate ||
		!energy_fate_by_triangle || !first_fate_location ||
		!subsequent_cx_transition ||
		!history_sampling)
		throw std::runtime_error(
			"Cannot write energy-resolved D CX source tally");
	all_source << std::scientific << std::setprecision(12);
	high_source << std::scientific << std::setprecision(12);
	first_source << std::scientific << std::setprecision(12);
	subsequent_source << std::scientific << std::setprecision(12);
	first_high_source << std::scientific << std::setprecision(12);
	subsequent_high_source << std::scientific << std::setprecision(12);
	for (int triangle = 0; triangle < num_trimesh_; ++triangle)
	{
		all_source << cxProductSourceTri_[triangle] << '\n';
		high_source << cxHighEnergyProductSourceTri_[triangle]
					<< '\n';
		first_source << cxFirstProductSourceTri_[triangle] << '\n';
		subsequent_source << cxSubsequentProductSourceTri_[triangle]
						  << '\n';
		first_high_source
			<< cxFirstHighEnergyProductSourceTri_[triangle] << '\n';
		subsequent_high_source
			<< cxSubsequentHighEnergyProductSourceTri_[triangle]
			<< '\n';
	}
	by_channel
		<< "triangle,last_cx_source,last_cx_source_name,"
		   "reaction_family,all_product_weight_s-1,"
		   "high_energy_product_weight_s-1\n"
		<< std::scientific << std::setprecision(12);
	for (const auto &[source, channel_source] :
		 cxProductSourceTriByChannel_)
	{
		const auto high_it =
			cxHighEnergyProductSourceTriByChannel_.find(source);
		const char *family =
			source == 3 ? "atomic_resonant_CX"
						 : source == 4 ? "molecular_D2_CX_product"
									 : "other_CX";
		for (int triangle = 0; triangle < num_trimesh_; ++triangle)
		{
			const double high =
				high_it != cxHighEnergyProductSourceTriByChannel_.end()
					? high_it->second[triangle]
					: 0.;
			if (channel_source[triangle] == 0. && high == 0.)
				continue;
			by_channel << triangle << ',' << source << ','
					   << sourcename(source) << ',' << family << ','
					   << channel_source[triangle] << ',' << high << '\n';
		}
	}

	const std::array<const char *, HighEnergyCxFateCount> fate_names{{
		"physical_wall", "target", "subsequent_cx", "ionization",
		"core_escape", "open_escape", "numerical_loss"}};
	auto channel_created_weight = [this](int source)
	{
		double total = 0.;
		const auto found = cxHighEnergyProductSourceTriByChannel_.find(source);
		if (found != cxHighEnergyProductSourceTriByChannel_.end())
			for (const double value : found->second)
				total += value;
		return total;
	};
	auto write_fates = [&](int source, const string &source_name,
						   const char *family, double created,
						   const auto &events, const auto &weights)
	{
		const HighEnergyCxFateBalance balance =
			calculateHighEnergyCxFateBalance(
				created, weights,
				"last_cx_source=" + std::to_string(source));
		for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
		{
			high_fate << source << ',' << source_name << ',' << family << ','
					  << fate_names[fate] << ',' << events[fate] << ','
					  << weights[fate] << ',' << created << ','
					  << (created > 0. ? weights[fate] / created : 0.) << ','
					  << balance.resolved_weight << ','
					  << balance.unresolved_weight << ','
					  << balance.accounted_weight << ','
					  << balance.balance_error << '\n';
		}
		high_fate << source << ',' << source_name << ',' << family
				  << ",unresolved_at_output,0,"
				  << balance.unresolved_weight << ','
				  << created << ','
				  << (created > 0.
						  ? balance.unresolved_weight / created
						  : 0.)
				  << ',' << balance.resolved_weight << ','
				  << balance.unresolved_weight << ','
				  << balance.accounted_weight << ','
				  << balance.balance_error << '\n';
	};

	high_fate
		<< "last_cx_source,last_cx_source_name,reaction_family,"
		   "first_fate,events,represented_weight_s-1,"
		   "created_weight_s-1,fraction_of_created,"
		   "resolved_fate_weight_s-1,unresolved_weight_s-1,"
		   "accounted_weight_s-1,balance_error_s-1\n"
		<< std::scientific << std::setprecision(12);
	double all_created = 0.;
	for (const double value : cxHighEnergyProductSourceTri_)
		all_created += value;
	write_fates(-1, "all", "all_CX", all_created,
				highEnergyCxFateEvents_, highEnergyCxFateWeight_);
	for (const auto &[source, channel_source] :
		 cxHighEnergyProductSourceTriByChannel_)
	{
		(void)channel_source;
		const auto event_it = highEnergyCxFateEventsByChannel_.find(source);
		const auto weight_it = highEnergyCxFateWeightByChannel_.find(source);
		const std::array<unsigned long long, HighEnergyCxFateCount>
			empty_events{};
		const std::array<double, HighEnergyCxFateCount> empty_weights{};
		const auto &events =
			event_it == highEnergyCxFateEventsByChannel_.end()
				? empty_events
				: event_it->second;
		const auto &weights =
			weight_it == highEnergyCxFateWeightByChannel_.end()
				? empty_weights
				: weight_it->second;
		const char *family =
			source == 3 ? "atomic_resonant_CX"
						 : source == 4 ? "molecular_D2_CX_product"
									 : "other_CX";
		write_fates(source, sourcename(source), family,
					channel_created_weight(source), events, weights);
	}

	const std::vector<double> birth_energy_edges = cxBirthEnergyEdgesEV();
	auto source_family = [](int source)
	{
		return source == -1
			? "all_CX"
			: source == 3
				? "atomic_resonant_CX"
				: source == 4
					? "molecular_D2_CX_product"
					: "other_CX";
	};
	auto source_name = [](int source)
	{
		return source == -1 ? string("all") : sourcename(source);
	};

	using SummaryKey = std::pair<int, int>;
	using SummaryFateKey = std::tuple<int, int, std::size_t>;
	std::map<SummaryKey, CxBirthTally> summary_birth;
	std::map<SummaryFateKey, CxFateTally> summary_fate;
	auto merge_direction_histogram = [](
		CxBirthTally::DirectionHistogram &destination,
		const CxBirthTally::DirectionHistogram &source)
	{
		for (std::size_t bin = 0; bin < CxBirthTally::PitchBinCount;
			 ++bin)
		{
			destination.pitch_events[bin] += source.pitch_events[bin];
			destination.pitch_weight[bin] += source.pitch_weight[bin];
		}
		for (std::size_t bin = 0;
			 bin < CxBirthTally::PoloidalAngleBinCount; ++bin)
		{
			destination.poloidal_angle_events[bin] +=
				source.poloidal_angle_events[bin];
			destination.poloidal_angle_weight[bin] +=
				source.poloidal_angle_weight[bin];
		}
		for (std::size_t bin = 0;
			 bin < CxBirthTally::PoloidalFractionBinCount; ++bin)
		{
			destination.poloidal_fraction_events[bin] +=
				source.poloidal_fraction_events[bin];
			destination.poloidal_fraction_weight[bin] +=
				source.poloidal_fraction_weight[bin];
		}
	};
	std::set<int> sources;
	sources.insert(-1);
	for (const auto &[key, tally] : cxBirthTallies_)
	{
		sources.insert(key.source);
		for (const int source : {-1, key.source})
		{
			CxBirthTally &summary =
				summary_birth[{source, key.energy_bin}];
			summary.events += tally.events;
			summary.weight += tally.weight;
			summary.weighted_local_ne += tally.weighted_local_ne;
			summary.weighted_local_ni += tally.weighted_local_ni;
			summary.weighted_local_Te += tally.weighted_local_Te;
			summary.weighted_local_Ti += tally.weighted_local_Ti;
			summary.weighted_local_ion_parallel_flow_energy +=
				tally.weighted_local_ion_parallel_flow_energy;
			merge_direction_histogram(
				summary.direction, tally.direction);
		}
	}
	for (const auto &[key, tally] : cxBirthFateTallies_)
		for (const int source : {-1, key.birth.source})
		{
			CxFateTally &summary =
				summary_fate[{source, key.birth.energy_bin, key.fate}];
			summary.events += tally.events;
			summary.weight += tally.weight;
			summary.neutral_neutral_any_events +=
				tally.neutral_neutral_any_events;
			summary.neutral_neutral_any_weight +=
				tally.neutral_neutral_any_weight;
			summary.weighted_neutral_neutral_collision_count +=
				tally.weighted_neutral_neutral_collision_count;
			summary.weighted_neutral_D_collision_count +=
				tally.weighted_neutral_D_collision_count;
			summary.weighted_neutral_D2_collision_count +=
				tally.weighted_neutral_D2_collision_count;
			summary.weighted_neutral_neutral_energy_change_eV +=
				tally.weighted_neutral_neutral_energy_change_eV;
			summary.weighted_neutral_neutral_abs_energy_change_eV +=
				tally.weighted_neutral_neutral_abs_energy_change_eV;
			merge_direction_histogram(
				summary.direction, tally.direction);
		}
	std::map<SummaryKey, CxBirthTally> direction_summary_birth =
		summary_birth;
	std::map<SummaryFateKey, CxFateTally> direction_summary_fate =
		summary_fate;
	for (const auto &[key, tally] : summary_birth)
		if (birth_energy_edges[key.second] >= MCHighEnergyThresholdEV)
		{
			CxBirthTally &aggregate = direction_summary_birth[{
				key.first, CxBirthTally::HighEnergyAggregateBin}];
			aggregate.events += tally.events;
			aggregate.weight += tally.weight;
			merge_direction_histogram(
				aggregate.direction, tally.direction);
		}
	for (const auto &[key, tally] : summary_fate)
	{
		const int source = std::get<0>(key);
		const int energy_bin = std::get<1>(key);
		const std::size_t fate = std::get<2>(key);
		if (birth_energy_edges[energy_bin] < MCHighEnergyThresholdEV)
			continue;
		CxFateTally &aggregate = direction_summary_fate[{
			source, CxBirthTally::HighEnergyAggregateBin, fate}];
		aggregate.events += tally.events;
		aggregate.weight += tally.weight;
		aggregate.neutral_neutral_any_events +=
			tally.neutral_neutral_any_events;
		aggregate.neutral_neutral_any_weight +=
			tally.neutral_neutral_any_weight;
		aggregate.weighted_neutral_neutral_collision_count +=
			tally.weighted_neutral_neutral_collision_count;
		aggregate.weighted_neutral_D_collision_count +=
			tally.weighted_neutral_D_collision_count;
		aggregate.weighted_neutral_D2_collision_count +=
			tally.weighted_neutral_D2_collision_count;
		aggregate.weighted_neutral_neutral_energy_change_eV +=
			tally.weighted_neutral_neutral_energy_change_eV;
		aggregate.weighted_neutral_neutral_abs_energy_change_eV +=
			tally.weighted_neutral_neutral_abs_energy_change_eV;
		merge_direction_histogram(
			aggregate.direction, tally.direction);
	}

	double energy_resolved_created = 0.;
	double energy_resolved_high_created = 0.;
	for (const auto &[key, tally] : summary_birth)
		if (key.first == -1)
		{
			energy_resolved_created += tally.weight;
			if (birth_energy_edges[key.second] >=
				MCHighEnergyThresholdEV)
				energy_resolved_high_created += tally.weight;
		}
	const double all_product_created = std::accumulate(
		cxProductSourceTri_.begin(), cxProductSourceTri_.end(), 0.);
	const double high_product_created = std::accumulate(
		cxHighEnergyProductSourceTri_.begin(),
		cxHighEnergyProductSourceTri_.end(), 0.);
	const double first_product_created = std::accumulate(
		cxFirstProductSourceTri_.begin(),
		cxFirstProductSourceTri_.end(), 0.);
	const double subsequent_product_created = std::accumulate(
		cxSubsequentProductSourceTri_.begin(),
		cxSubsequentProductSourceTri_.end(), 0.);
	const double first_high_product_created = std::accumulate(
		cxFirstHighEnergyProductSourceTri_.begin(),
		cxFirstHighEnergyProductSourceTri_.end(), 0.);
	const double subsequent_high_product_created = std::accumulate(
		cxSubsequentHighEnergyProductSourceTri_.begin(),
		cxSubsequentHighEnergyProductSourceTri_.end(), 0.);
	auto require_created_match = [](double resolved, double reference,
									const char *label)
	{
		const double tolerance =
			HighEnergyCxFateBalanceRelativeTolerance *
			std::max({1., std::abs(resolved), std::abs(reference)});
		if (std::abs(resolved - reference) > tolerance)
			throw std::runtime_error(
				string("Energy-resolved CX birth tally does not match ") +
				label);
	};
	if (WallH5Level >= 2)
	{
		require_created_match(
			energy_resolved_created, all_product_created,
			"all-product source");
		require_created_match(
			energy_resolved_high_created, high_product_created,
			"high-energy product source");
		require_created_match(
			first_product_created + subsequent_product_created,
			all_product_created, "first plus subsequent CX products");
		require_created_match(
			first_high_product_created +
				subsequent_high_product_created,
			high_product_created,
			"first plus subsequent high-energy CX products");
	}

	auto combine_birth_history = [&](int source, int energy_bin)
	{
		CxCombinedHistoryMoments combined;
		combined.valid = !cxHistoryCountBySamplingStratum_.empty();
		for (const auto &[sampling_stratum, count] :
			 cxHistoryCountBySamplingStratum_)
		{
			const auto moment_it = cxBirthHistoryMoments_.find(
				{source, energy_bin, sampling_stratum});
			const CxHistoryScoreMoments empty;
			const CxHistoryScoreMoments &moments =
				moment_it == cxBirthHistoryMoments_.end()
					? empty
					: moment_it->second;
			accumulateCxHistoryScoreMoments(
				combined, count, moments, "birth score");
		}
		return combined;
	};
	auto combine_fate_history = [&](
		int source, int energy_bin, std::size_t fate)
	{
		CxCombinedFateHistoryMoments combined;
		combined.score.valid =
			!cxHistoryCountBySamplingStratum_.empty();
		for (const auto &[sampling_stratum, count] :
			 cxHistoryCountBySamplingStratum_)
		{
			const auto fate_it = cxFateHistoryMoments_.find(
				{{source, energy_bin, sampling_stratum}, fate});
			const CxHistoryFateMoments empty_fate;
			const CxHistoryFateMoments &fate_moments =
				fate_it == cxFateHistoryMoments_.end()
					? empty_fate
					: fate_it->second;
			const auto birth_it = cxBirthHistoryMoments_.find(
				{source, energy_bin, sampling_stratum});
			const CxHistoryScoreMoments empty_birth;
			const CxHistoryScoreMoments &birth_moments =
				birth_it == cxBirthHistoryMoments_.end()
					? empty_birth
					: birth_it->second;
			accumulateCxHistoryFateMoments(
				combined, count, birth_moments, fate_moments,
				"fate score");
		}
		return combined;
	};
	auto combine_direction_birth_history = [&] (
		int source, int energy_bin, int metric, int direction_bin)
	{
		CxCombinedHistoryMoments combined;
		combined.valid = !cxHistoryCountBySamplingStratum_.empty();
		for (const auto &[sampling_stratum, count] :
			 cxHistoryCountBySamplingStratum_)
		{
			const auto moment_it =
				cxDirectionBirthHistoryMoments_.find({
					source, energy_bin, metric, direction_bin,
					sampling_stratum});
			const CxHistoryScoreMoments empty;
			const CxHistoryScoreMoments &moments =
				moment_it == cxDirectionBirthHistoryMoments_.end()
					? empty
					: moment_it->second;
			accumulateCxHistoryScoreMoments(
				combined, count, moments,
				"direction birth score");
		}
		return combined;
	};
	auto combine_direction_fate_history = [&] (
		int source, int energy_bin, int metric, int direction_bin,
		std::size_t fate)
	{
		CxCombinedFateHistoryMoments combined;
		combined.score.valid =
			!cxHistoryCountBySamplingStratum_.empty();
		for (const auto &[sampling_stratum, count] :
			 cxHistoryCountBySamplingStratum_)
		{
			const CxDirectionHistoryFateMomentKey fate_key{{
				source, energy_bin, metric, direction_bin,
				sampling_stratum}, fate};
			const auto fate_it =
				cxDirectionFateHistoryMoments_.find(fate_key);
			const CxHistoryFateMoments empty_fate;
			const CxHistoryFateMoments &fate_moments =
				fate_it == cxDirectionFateHistoryMoments_.end()
					? empty_fate
					: fate_it->second;
			const auto birth_it =
				cxDirectionBirthHistoryMoments_.find({
					source, energy_bin, metric, direction_bin,
					sampling_stratum});
			const CxHistoryScoreMoments empty_birth;
			const CxHistoryScoreMoments &birth_moments =
				birth_it == cxDirectionBirthHistoryMoments_.end()
					? empty_birth
					: birth_it->second;
			accumulateCxHistoryFateMoments(
				combined, count, birth_moments, fate_moments,
				"direction fate score");
		}
		return combined;
	};
	history_sampling
		<< "sampling_stratum,primary_species,primary_source,"
		   "history_count\n";
	for (const auto &[sampling_stratum, count] :
		 cxHistoryCountBySamplingStratum_)
		history_sampling
			<< sampling_stratum << ','
			<< sampling_stratum / CxSamplingSourceStride << ','
			<< sampling_stratum % CxSamplingSourceStride << ','
			<< count << '\n';

	direction_fate
		<< "last_cx_source,last_cx_source_name,reaction_family,"
		   "energy_bin,energy_scope,energy_low_eV,energy_high_eV,"
		   "direction_metric,"
		   "direction_unit,direction_bin,direction_low,direction_high,"
		   "record_type,events,represented_weight_s-1,created_bin_events,"
		   "created_bin_weight_s-1,fraction_of_direction_bin_created,"
		   "fraction_of_energy_bin_created,resolved_fate_weight_s-1,"
		   "unresolved_weight_s-1,accounted_weight_s-1,balance_error_s-1,"
		   "history_count,created_nonzero_history_count,"
		   "created_history_sum_sq,created_variance_of_sum,"
		   "created_standard_error,fate_nonzero_history_count,"
		   "fate_history_sum_sq,fate_variance_of_sum,fate_standard_error,"
		   "created_fate_history_cross_sum,created_fate_covariance_of_sum,"
		   "fraction_standard_error,fraction_ci95_low,fraction_ci95_high,"
		   "uncertainty_valid\n"
		<< std::scientific << std::setprecision(12);
	auto write_direction_metric = [&](
		int source, int energy_bin, int metric_index,
		const CxBirthTally &birth,
		const char *metric, const char *unit, double metric_low,
		double metric_high, const auto &created_events,
		const auto &created_weights,
		const auto &fate_event_accessor,
		const auto &fate_weight_accessor)
	{
		const double bin_width =
			(metric_high - metric_low) /
			static_cast<double>(created_weights.size());
		for (std::size_t bin = 0; bin < created_weights.size(); ++bin)
		{
			const double created = created_weights[bin];
			if (created == 0. && created_events[bin] == 0)
				continue;
			std::array<unsigned long long, HighEnergyCxFateCount>
				fate_events{};
			std::array<double, HighEnergyCxFateCount> fate_weights{};
			for (std::size_t fate = 0; fate < HighEnergyCxFateCount;
				 ++fate)
			{
				const auto fate_it = direction_summary_fate.find(
					{source, energy_bin, fate});
				if (fate_it == direction_summary_fate.end())
					continue;
				fate_events[fate] = fate_event_accessor(
					fate_it->second.direction, bin);
				fate_weights[fate] = fate_weight_accessor(
					fate_it->second.direction, bin);
			}
			const HighEnergyCxFateBalance balance =
				calculateHighEnergyCxFateBalance(
					created, fate_weights,
					"direction_metric=" + string(metric) +
						",direction_bin=" + std::to_string(bin) +
						",energy_bin=" +
						std::to_string(energy_bin) +
						",last_cx_source=" +
						std::to_string(source));
			const double low = metric_low + bin_width * bin;
			const double high = low + bin_width;
			const bool high_energy_aggregate =
				energy_bin == CxBirthTally::HighEnergyAggregateBin;
			const double energy_low = high_energy_aggregate
				? MCHighEnergyThresholdEV
				: birth_energy_edges[energy_bin];
			const double energy_high = high_energy_aggregate
				? std::numeric_limits<double>::infinity()
				: birth_energy_edges[energy_bin + 1];
			const CxCombinedHistoryMoments birth_history =
				combine_direction_birth_history(
					source, energy_bin, metric_index,
					static_cast<int>(bin));
			if (WallH5Level >= 2)
			{
				const string context =
					"history-level direction birth score source=" +
					std::to_string(source) + ",energy_bin=" +
					std::to_string(energy_bin) + ",metric=" +
					std::to_string(metric_index) + ",direction_bin=" +
					std::to_string(bin);
				require_created_match(
					birth_history.sum, created,
					context.c_str());
			}
			const std::size_t created_record =
				std::numeric_limits<std::size_t>::max();
			auto write_row = [&](const char *record_type,
				unsigned long long events, double weight,
				std::size_t fate_index)
			{
				CxCombinedFateHistoryMoments fate_history;
				if (fate_index == created_record)
				{
					fate_history.score = birth_history;
					fate_history.birth_fate_cross_sum =
						birth_history.sum_sq;
					fate_history.covariance_of_sums =
						birth_history.variance_of_sum;
				}
				else
					fate_history = combine_direction_fate_history(
						source, energy_bin, metric_index,
						static_cast<int>(bin), fate_index);
				if (WallH5Level >= 2)
				{
					const string context =
						"history-level direction fate score source=" +
						std::to_string(source) + ",energy_bin=" +
						std::to_string(energy_bin) + ",metric=" +
						std::to_string(metric_index) +
						",direction_bin=" + std::to_string(bin) +
						",fate=" + std::to_string(fate_index) +
						",history_sum=" +
						std::to_string(fate_history.score.sum) +
						",event_weight=" + std::to_string(weight);
					require_created_match(
						fate_history.score.sum, weight,
						context.c_str());
				}
				const double fraction =
					created > 0. ? weight / created : 0.;
				const bool uncertainty_valid =
					birth_history.valid && fate_history.score.valid &&
					birth_history.history_count ==
						fate_history.score.history_count &&
					created > 0.;
				double fraction_variance = 0.;
				if (uncertainty_valid)
					fraction_variance = cxFateFractionVariance(
						birth_history, fate_history, created, fraction,
						"direction bin");
				const double fraction_se = uncertainty_valid
					? std::sqrt(fraction_variance)
					: std::numeric_limits<double>::quiet_NaN();
				const double ci_low = uncertainty_valid
					? std::max(0., fraction - 1.96 * fraction_se)
					: std::numeric_limits<double>::quiet_NaN();
				const double ci_high = uncertainty_valid
					? std::min(1., fraction + 1.96 * fraction_se)
					: std::numeric_limits<double>::quiet_NaN();
				direction_fate
					<< source << ',' << source_name(source) << ','
					<< source_family(source) << ',' << energy_bin << ','
					<< (high_energy_aggregate
							? "high_energy_aggregate"
							: "resolved_bin")
					<< ',' << energy_low << ',' << energy_high << ','
					<< metric << ',' << unit << ',' << bin << ','
					<< low << ',' << high << ',' << record_type << ','
					<< events << ',' << weight << ','
					<< created_events[bin] << ',' << created << ','
					<< fraction << ','
					<< (birth.weight > 0. ? weight / birth.weight : 0.)
					<< ',' << balance.resolved_weight << ','
					<< balance.unresolved_weight << ','
					<< balance.accounted_weight << ','
					<< balance.balance_error << ','
					<< birth_history.history_count << ','
					<< birth_history.nonzero_histories << ','
					<< birth_history.sum_sq << ','
					<< birth_history.variance_of_sum << ','
					<< std::sqrt(birth_history.variance_of_sum) << ','
					<< fate_history.score.nonzero_histories << ','
					<< fate_history.score.sum_sq << ','
					<< fate_history.score.variance_of_sum << ','
					<< std::sqrt(
						   fate_history.score.variance_of_sum) << ','
					<< fate_history.birth_fate_cross_sum << ','
					<< fate_history.covariance_of_sums << ','
					<< fraction_se << ',' << ci_low << ',' << ci_high
					<< ',' << static_cast<int>(uncertainty_valid) << '\n';
			};
			write_row(
				"created", created_events[bin], created,
				created_record);
			for (std::size_t fate = 0; fate < HighEnergyCxFateCount;
				 ++fate)
				write_row(
					fate_names[fate], fate_events[fate],
					fate_weights[fate], fate);
			write_row(
				"unresolved_at_output", 0,
				balance.unresolved_weight, HighEnergyCxFateCount);
		}
	};
	std::vector<int> direction_energy_bins{
		CxBirthTally::HighEnergyAggregateBin};
	for (int energy_bin = 0;
		 energy_bin < static_cast<int>(birth_energy_edges.size()) - 1;
		 ++energy_bin)
		direction_energy_bins.push_back(energy_bin);
	for (const int source : sources)
		for (const int energy_bin : direction_energy_bins)
		{
			const auto birth_it =
				direction_summary_birth.find({source, energy_bin});
			if (birth_it == direction_summary_birth.end())
				continue;
			const CxBirthTally &birth = birth_it->second;
			write_direction_metric(
				source, energy_bin,
				CxBirthTally::DirectionMetricPitch, birth,
				"parallel_pitch_cosine",
				"dimensionless", -1., 1.,
				birth.direction.pitch_events,
				birth.direction.pitch_weight,
				[](const auto &histogram, std::size_t bin)
				{ return histogram.pitch_events[bin]; },
				[](const auto &histogram, std::size_t bin)
				{ return histogram.pitch_weight[bin]; });
			write_direction_metric(
				source, energy_bin,
				CxBirthTally::DirectionMetricPoloidalAngle, birth,
				"poloidal_angle",
				"degree", -180., 180.,
				birth.direction.poloidal_angle_events,
				birth.direction.poloidal_angle_weight,
				[](const auto &histogram, std::size_t bin)
				{ return histogram.poloidal_angle_events[bin]; },
				[](const auto &histogram, std::size_t bin)
				{ return histogram.poloidal_angle_weight[bin]; });
			write_direction_metric(
				source, energy_bin,
				CxBirthTally::DirectionMetricPoloidalFraction, birth,
				"poloidal_speed_fraction",
				"dimensionless", 0., 1.,
				birth.direction.poloidal_fraction_events,
				birth.direction.poloidal_fraction_weight,
				[](const auto &histogram, std::size_t bin)
				{ return histogram.poloidal_fraction_events[bin]; },
				[](const auto &histogram, std::size_t bin)
				{ return histogram.poloidal_fraction_weight[bin]; });
		}

	energy_fate
		<< "last_cx_source,last_cx_source_name,reaction_family,"
		   "energy_bin,energy_low_eV,energy_high_eV,first_fate,"
		   "events,represented_weight_s-1,created_events,"
		   "created_weight_s-1,fraction_of_created,"
		   "resolved_fate_weight_s-1,unresolved_weight_s-1,"
		   "accounted_weight_s-1,balance_error_s-1,"
		   "birth_weighted_local_ne_m-3,"
		   "birth_weighted_local_ni_m-3,"
		   "birth_weighted_local_Te_eV,"
		   "birth_weighted_local_Ti_eV,"
		   "birth_weighted_local_D_parallel_flow_energy_eV,"
		   "neutral_neutral_any_events,"
		   "neutral_neutral_any_weight_s-1,"
		   "fraction_of_fate_with_neutral_neutral,"
		   "fraction_of_created_with_neutral_neutral,"
		   "weighted_neutral_neutral_collision_count_s-1,"
		   "mean_neutral_neutral_collisions_per_fated_birth,"
		   "mean_neutral_D_collisions_per_fated_birth,"
		   "mean_neutral_D2_collisions_per_fated_birth,"
		   "mean_neutral_neutral_energy_change_eV_per_fated_birth,"
		   "mean_neutral_neutral_abs_energy_change_eV_per_fated_birth,"
		   "neutral_neutral_process_uncertainty_status,"
		   "history_count,created_nonzero_history_count,"
		   "created_history_sum_sq,created_variance_of_sum,"
		   "created_standard_error,fate_nonzero_history_count,"
		   "fate_history_sum_sq,fate_variance_of_sum,"
		   "fate_standard_error,created_fate_history_cross_sum,"
		   "created_fate_covariance_of_sum,fraction_standard_error,"
		   "fraction_ci95_low,fraction_ci95_high,"
		   "uncertainty_valid\n"
		<< std::scientific << std::setprecision(12);
	for (const int source : sources)
		for (int energy_bin = 0;
			 energy_bin < static_cast<int>(birth_energy_edges.size()) - 1;
			 ++energy_bin)
		{
			const auto birth_it =
				summary_birth.find({source, energy_bin});
			if (birth_it == summary_birth.end())
				continue;
			const CxBirthTally &birth = birth_it->second;
			std::array<unsigned long long, HighEnergyCxFateCount>
				events{};
			std::array<double, HighEnergyCxFateCount> weights{};
			std::array<CxFateTally, HighEnergyCxFateCount>
				fate_tallies{};
			for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
			{
				const auto fate_it =
					summary_fate.find({source, energy_bin, fate});
				if (fate_it == summary_fate.end())
					continue;
				events[fate] = fate_it->second.events;
				weights[fate] = fate_it->second.weight;
				fate_tallies[fate] = fate_it->second;
			}
			const HighEnergyCxFateBalance balance =
				calculateHighEnergyCxFateBalance(
					birth.weight, weights,
					"energy_bin=" + std::to_string(energy_bin) +
						",last_cx_source=" + std::to_string(source));
			const double mean_ne = birth.weight > 0.
				? birth.weighted_local_ne / birth.weight
				: 0.;
			const double mean_ni = birth.weight > 0.
				? birth.weighted_local_ni / birth.weight
				: 0.;
			const double mean_Te = birth.weight > 0.
				? birth.weighted_local_Te / birth.weight
				: 0.;
			const double mean_Ti = birth.weight > 0.
				? birth.weighted_local_Ti / birth.weight
				: 0.;
			const double mean_parallel_flow_energy = birth.weight > 0.
				? birth.weighted_local_ion_parallel_flow_energy /
					birth.weight
				: 0.;
			auto write_energy_fate_row = [&](const char *fate_name,
											 std::size_t fate_index,
											 unsigned long long fate_events,
											 double fate_weight,
											 const CxFateTally &process)
			{
				const CxCombinedHistoryMoments birth_history =
					combine_birth_history(source, energy_bin);
				const CxCombinedFateHistoryMoments fate_history =
					combine_fate_history(
						source, energy_bin, fate_index);
				if (WallH5Level >= 2)
				{
					require_created_match(
						birth_history.sum, birth.weight,
						"history-level birth score");
					require_created_match(
						fate_history.score.sum, fate_weight,
						"history-level fate score");
				}
				const double fraction =
					birth.weight > 0.
						? fate_weight / birth.weight
						: 0.;
				bool uncertainty_valid =
					birth_history.valid &&
					fate_history.score.valid &&
					birth_history.history_count ==
						fate_history.score.history_count &&
					birth.weight > 0.;
				double fraction_variance = 0.;
				if (uncertainty_valid)
					fraction_variance = cxFateFractionVariance(
						birth_history, fate_history, birth.weight,
						fraction, "energy bin");
				const double fraction_se =
					uncertainty_valid
						? std::sqrt(fraction_variance)
						: std::numeric_limits<double>::quiet_NaN();
				const double ci_low =
					uncertainty_valid
						? std::max(0., fraction - 1.96 * fraction_se)
						: std::numeric_limits<double>::quiet_NaN();
				const double ci_high =
					uncertainty_valid
						? std::min(1., fraction + 1.96 * fraction_se)
						: std::numeric_limits<double>::quiet_NaN();
				const bool process_valid =
					fate_index < HighEnergyCxFateCount && fate_weight > 0.;
				const double nn_fraction_of_fate = process_valid
					? process.neutral_neutral_any_weight / fate_weight
					: 0.;
				const double nn_fraction_of_created = birth.weight > 0.
					? process.neutral_neutral_any_weight / birth.weight
					: 0.;
				const double mean_nn_count = process_valid
					? process.weighted_neutral_neutral_collision_count /
						fate_weight
					: 0.;
				const double mean_D_count = process_valid
					? process.weighted_neutral_D_collision_count /
						fate_weight
					: 0.;
				const double mean_D2_count = process_valid
					? process.weighted_neutral_D2_collision_count /
						fate_weight
					: 0.;
				const double mean_nn_energy_change = process_valid
					? process.weighted_neutral_neutral_energy_change_eV /
						fate_weight
					: 0.;
				const double mean_nn_abs_energy_change = process_valid
					? process
						  .weighted_neutral_neutral_abs_energy_change_eV /
						fate_weight
					: 0.;
				energy_fate
					<< source << ',' << source_name(source) << ','
					<< source_family(source) << ',' << energy_bin << ','
					<< birth_energy_edges[energy_bin] << ','
					<< birth_energy_edges[energy_bin + 1] << ','
					<< fate_name << ',' << fate_events << ','
					<< fate_weight << ',' << birth.events << ','
					<< birth.weight << ','
					<< fraction
					<< ',' << balance.resolved_weight << ','
					<< balance.unresolved_weight << ','
					<< balance.accounted_weight << ','
					<< balance.balance_error << ','
					<< mean_ne << ',' << mean_ni << ','
					<< mean_Te << ',' << mean_Ti << ','
					<< mean_parallel_flow_energy << ','
					<< process.neutral_neutral_any_events << ','
					<< process.neutral_neutral_any_weight << ','
					<< nn_fraction_of_fate << ','
					<< nn_fraction_of_created << ','
					<< process
						   .weighted_neutral_neutral_collision_count
					<< ',' << mean_nn_count << ',' << mean_D_count << ','
					<< mean_D2_count << ',' << mean_nn_energy_change << ','
					<< mean_nn_abs_energy_change << ','
					<< (process_valid
							? "point_estimate_no_history_covariance"
							: "not_applicable")
					<< ','
					<< birth_history.history_count << ','
					<< birth_history.nonzero_histories << ','
					<< birth_history.sum_sq << ','
					<< birth_history.variance_of_sum << ','
					<< std::sqrt(
						   birth_history.variance_of_sum)
					<< ','
					<< fate_history.score.nonzero_histories << ','
					<< fate_history.score.sum_sq << ','
					<< fate_history.score.variance_of_sum << ','
					<< std::sqrt(
						   fate_history.score.variance_of_sum)
					<< ','
					<< fate_history.birth_fate_cross_sum << ','
					<< fate_history.covariance_of_sums << ','
					<< fraction_se << ',' << ci_low << ','
					<< ci_high << ','
					<< static_cast<int>(uncertainty_valid)
					<< '\n';
			};
			for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
				write_energy_fate_row(
					fate_names[fate], fate, events[fate],
					weights[fate], fate_tallies[fate]);
			const CxFateTally empty_process;
			write_energy_fate_row(
				"unresolved_at_output", HighEnergyCxFateCount,
				0, balance.unresolved_weight, empty_process);
		}

	energy_fate_by_triangle
		<< "triangle,last_cx_source,last_cx_source_name,reaction_family,"
		   "energy_bin,energy_low_eV,energy_high_eV,record_type,"
		   "events,represented_weight_s-1,fraction_of_created,"
		   "created_weight_s-1,birth_weighted_local_ne_m-3,"
		   "birth_weighted_local_ni_m-3,birth_weighted_local_Te_eV,"
		   "birth_weighted_local_Ti_eV,"
		   "birth_weighted_local_D_parallel_flow_energy_eV,"
		   "neutral_neutral_any_events,"
		   "neutral_neutral_any_weight_s-1,"
		   "fraction_of_record_with_neutral_neutral,"
		   "fraction_of_created_with_neutral_neutral,"
		   "mean_neutral_neutral_collisions_per_record,"
		   "mean_neutral_D_collisions_per_record,"
		   "mean_neutral_D2_collisions_per_record,"
		   "mean_neutral_neutral_energy_change_eV_per_record,"
		   "mean_neutral_neutral_abs_energy_change_eV_per_record,"
		   "neutral_neutral_process_uncertainty_status\n"
		<< std::scientific << std::setprecision(12);
	for (const auto &[birth_key, birth] : cxBirthTallies_)
	{
		std::array<double, HighEnergyCxFateCount> weights{};
		std::array<unsigned long long, HighEnergyCxFateCount> events{};
		std::array<CxFateTally, HighEnergyCxFateCount> fate_tallies{};
		for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
		{
			const auto fate_it = cxBirthFateTallies_.find(
				CxBirthFateKey{birth_key, fate});
			if (fate_it == cxBirthFateTallies_.end())
				continue;
			events[fate] = fate_it->second.events;
			weights[fate] = fate_it->second.weight;
			fate_tallies[fate] = fate_it->second;
		}
		const HighEnergyCxFateBalance balance =
			calculateHighEnergyCxFateBalance(
				birth.weight, weights,
				"triangle=" + std::to_string(birth_key.triangle) +
					",energy_bin=" +
					std::to_string(birth_key.energy_bin) +
					",last_cx_source=" +
					std::to_string(birth_key.source));
		const double mean_ne = birth.weight > 0.
			? birth.weighted_local_ne / birth.weight
			: 0.;
		const double mean_ni = birth.weight > 0.
			? birth.weighted_local_ni / birth.weight
			: 0.;
		const double mean_Te = birth.weight > 0.
			? birth.weighted_local_Te / birth.weight
			: 0.;
		const double mean_Ti = birth.weight > 0.
			? birth.weighted_local_Ti / birth.weight
			: 0.;
		const double mean_parallel_flow_energy = birth.weight > 0.
			? birth.weighted_local_ion_parallel_flow_energy / birth.weight
			: 0.;
		auto write_spatial_row = [&](const char *record_type,
									 unsigned long long row_events,
									 double row_weight,
									 const CxFateTally &process,
									 bool process_valid)
		{
			const double nn_fraction_of_record =
				process_valid && row_weight > 0.
					? process.neutral_neutral_any_weight / row_weight
					: 0.;
			const double nn_fraction_of_created = birth.weight > 0.
				? process.neutral_neutral_any_weight / birth.weight
				: 0.;
			const double mean_nn_count =
				process_valid && row_weight > 0.
					? process.weighted_neutral_neutral_collision_count /
						row_weight
					: 0.;
			const double mean_D_count =
				process_valid && row_weight > 0.
					? process.weighted_neutral_D_collision_count /
						row_weight
					: 0.;
			const double mean_D2_count =
				process_valid && row_weight > 0.
					? process.weighted_neutral_D2_collision_count /
						row_weight
					: 0.;
			const double mean_nn_energy_change =
				process_valid && row_weight > 0.
					? process.weighted_neutral_neutral_energy_change_eV /
						row_weight
					: 0.;
			const double mean_nn_abs_energy_change =
				process_valid && row_weight > 0.
					? process
						  .weighted_neutral_neutral_abs_energy_change_eV /
						row_weight
					: 0.;
			energy_fate_by_triangle
				<< birth_key.triangle << ',' << birth_key.source << ','
				<< source_name(birth_key.source) << ','
				<< source_family(birth_key.source) << ','
				<< birth_key.energy_bin << ','
				<< birth_energy_edges[birth_key.energy_bin] << ','
				<< birth_energy_edges[birth_key.energy_bin + 1] << ','
				<< record_type << ',' << row_events << ','
				<< row_weight << ','
				<< (birth.weight > 0. ? row_weight / birth.weight : 0.)
				<< ',' << birth.weight << ',' << mean_ne << ','
				<< mean_ni << ',' << mean_Te << ',' << mean_Ti << ','
				<< mean_parallel_flow_energy << ','
				<< process.neutral_neutral_any_events << ','
				<< process.neutral_neutral_any_weight << ','
				<< nn_fraction_of_record << ','
				<< nn_fraction_of_created << ',' << mean_nn_count << ','
				<< mean_D_count << ',' << mean_D2_count << ','
				<< mean_nn_energy_change << ','
				<< mean_nn_abs_energy_change << ','
				<< (process_valid
						? "point_estimate_no_history_covariance"
						: "not_applicable")
				<< '\n';
		};
		const CxFateTally empty_process;
		write_spatial_row(
			"created", birth.events, birth.weight, empty_process, false);
		for (std::size_t fate = 0; fate < HighEnergyCxFateCount; ++fate)
			if (events[fate] > 0 || weights[fate] > 0.)
				write_spatial_row(
					fate_names[fate], events[fate], weights[fate],
					fate_tallies[fate], true);
		if (balance.unresolved_weight > 0.)
			write_spatial_row(
				"unresolved_at_output", 0, balance.unresolved_weight,
				empty_process, false);
	}

	first_fate_location
		<< "birth_triangle,first_fate_triangle,last_cx_source,"
		   "last_cx_source_name,reaction_family,energy_bin,"
		   "energy_low_eV,energy_high_eV,first_fate,events,"
		   "represented_weight_s-1,mean_path_length_to_fate_m,"
		   "mean_energy_before_fate_eV,uncertainty_status\n"
		<< std::scientific << std::setprecision(12);
	std::map<CxBirthFateKey, CxFateLocationTally> location_totals;
	for (const auto &[key, tally] : cxBirthFateLocationTallies_)
	{
		if (key.fate !=
				static_cast<std::size_t>(HighEnergyCxFate::SubsequentCx) &&
			key.fate !=
				static_cast<std::size_t>(HighEnergyCxFate::Ionization))
			throw std::runtime_error(
				"Unexpected non-volume fate in CX fate-location tally");
		CxFateLocationTally &total =
			location_totals[{key.birth, key.fate}];
		total.events += tally.events;
		total.weight += tally.weight;
		total.weighted_path_length_m += tally.weighted_path_length_m;
		total.weighted_energy_before_fate_eV +=
			tally.weighted_energy_before_fate_eV;
		first_fate_location
			<< key.birth.triangle << ',' << key.fate_triangle << ','
			<< key.birth.source << ',' << source_name(key.birth.source)
			<< ',' << source_family(key.birth.source) << ','
			<< key.birth.energy_bin << ','
			<< birth_energy_edges[key.birth.energy_bin] << ','
			<< birth_energy_edges[key.birth.energy_bin + 1] << ','
			<< fate_names[key.fate] << ',' << tally.events << ','
			<< tally.weight << ','
			<< (tally.weight > 0.
					? tally.weighted_path_length_m / tally.weight
					: 0.)
			<< ','
			<< (tally.weight > 0.
					? tally.weighted_energy_before_fate_eV / tally.weight
					: 0.)
			<< ",point_estimate_no_history_covariance\n";
	}
	for (const auto &[fate_key, fate_tally] : cxBirthFateTallies_)
	{
		if (fate_key.fate !=
				static_cast<std::size_t>(HighEnergyCxFate::SubsequentCx) &&
			fate_key.fate !=
				static_cast<std::size_t>(HighEnergyCxFate::Ionization))
			continue;
		const auto found = location_totals.find(fate_key);
		const CxFateLocationTally empty_location;
		const CxFateLocationTally &location =
			found == location_totals.end() ? empty_location : found->second;
		const double scale = std::max({1., std::abs(fate_tally.weight),
									 std::abs(location.weight)});
		if (location.events != fate_tally.events ||
			std::abs(location.weight - fate_tally.weight) >
				HighEnergyCxFateBalanceRelativeTolerance * scale)
			throw std::runtime_error(
				"CX first-fate location tally does not close to birth-fate tally");
	}

	subsequent_cx_transition
		<< "birth_triangle,first_fate_triangle,previous_last_cx_source,"
		   "previous_last_cx_source_name,previous_reaction_family,"
		   "birth_energy_bin,birth_energy_low_eV,birth_energy_high_eV,"
		   "next_last_cx_source,next_last_cx_source_name,"
		   "next_reaction_family,post_cx_energy_bin,"
		   "post_cx_energy_low_eV,post_cx_energy_high_eV,"
		   "post_cx_high_energy,turn_cosine_bin,turn_cosine_low,"
		   "turn_cosine_high,direction_valid,events,"
		   "represented_weight_s-1,mean_pre_cx_energy_eV,"
		   "mean_post_cx_energy_eV,mean_energy_change_eV,"
		   "mean_turn_cosine,mean_pre_unit_vR,mean_pre_unit_vZ,"
		   "mean_pre_unit_vphi,mean_post_unit_vR,mean_post_unit_vZ,"
		   "mean_post_unit_vphi,mean_delta_unit_vR,"
		   "mean_delta_unit_vZ,mean_delta_unit_vphi,"
		   "uncertainty_status\n"
		<< std::scientific << std::setprecision(12);
	std::map<CxBirthFateLocationKey, CxFateLocationTally>
		transition_totals;
	for (const auto &[key, tally] : cxSubsequentTransitionTallies_)
	{
		const CxBirthFateLocationKey location_key{
			key.birth, key.fate_triangle,
			static_cast<std::size_t>(HighEnergyCxFate::SubsequentCx)};
		CxFateLocationTally &total = transition_totals[location_key];
		total.events += tally.events;
		total.weight += tally.weight;
		const bool direction_valid = key.turn_cosine_bin >= 0;
		const double turn_low = direction_valid
			? -1. + 2. * key.turn_cosine_bin /
					static_cast<double>(CxSubsequentTurnBinCount)
			: std::numeric_limits<double>::quiet_NaN();
		const double turn_high = direction_valid
			? -1. + 2. * (key.turn_cosine_bin + 1) /
					static_cast<double>(CxSubsequentTurnBinCount)
			: std::numeric_limits<double>::quiet_NaN();
		const bool post_high =
			birth_energy_edges[key.post_cx_energy_bin] >=
			MCHighEnergyThresholdEV;
		const double mean_pre = tally.weight > 0.
			? tally.weighted_pre_energy_eV / tally.weight
			: 0.;
		const double mean_post = tally.weight > 0.
			? tally.weighted_post_energy_eV / tally.weight
			: 0.;
		const double invalid_direction =
			std::numeric_limits<double>::quiet_NaN();
		double mean_pre_direction[3]{
			invalid_direction, invalid_direction, invalid_direction};
		double mean_post_direction[3]{
			invalid_direction, invalid_direction, invalid_direction};
		if (direction_valid && tally.weight > 0.)
			for (int component = 0; component < 3; ++component)
			{
				mean_pre_direction[component] =
					tally.weighted_pre_unit_velocity[component] / tally.weight;
				mean_post_direction[component] =
					tally.weighted_post_unit_velocity[component] / tally.weight;
			}
		subsequent_cx_transition
			<< key.birth.triangle << ',' << key.fate_triangle << ','
			<< key.birth.source << ',' << source_name(key.birth.source)
			<< ',' << source_family(key.birth.source) << ','
			<< key.birth.energy_bin << ','
			<< birth_energy_edges[key.birth.energy_bin] << ','
			<< birth_energy_edges[key.birth.energy_bin + 1] << ','
			<< key.next_cx_source << ','
			<< source_name(key.next_cx_source) << ','
			<< source_family(key.next_cx_source) << ','
			<< key.post_cx_energy_bin << ','
			<< birth_energy_edges[key.post_cx_energy_bin] << ','
			<< birth_energy_edges[key.post_cx_energy_bin + 1] << ','
			<< static_cast<int>(post_high) << ','
			<< key.turn_cosine_bin << ',' << turn_low << ',' << turn_high
			<< ',' << static_cast<int>(direction_valid) << ','
			<< tally.events << ',' << tally.weight << ',' << mean_pre << ','
			<< mean_post << ',' << mean_post - mean_pre << ','
			<< (tally.weight > 0.
					? tally.weighted_turn_cosine / tally.weight
					: 0.)
			<< ',' << mean_pre_direction[0] << ',' << mean_pre_direction[1]
			<< ',' << mean_pre_direction[2] << ','
			<< mean_post_direction[0] << ',' << mean_post_direction[1]
			<< ',' << mean_post_direction[2] << ','
			<< mean_post_direction[0] - mean_pre_direction[0] << ','
			<< mean_post_direction[1] - mean_pre_direction[1] << ','
			<< mean_post_direction[2] - mean_pre_direction[2]
			<< ",point_estimate_no_history_covariance\n";
	}
	if (subsequent_cx_transition_pending_)
		throw std::runtime_error(
			"Unfinished subsequent-CX transition at output");
	std::size_t subsequent_cx_location_key_count = 0;
	for (const auto &[location_key, location] : cxBirthFateLocationTallies_)
	{
		if (location_key.fate !=
			static_cast<std::size_t>(HighEnergyCxFate::SubsequentCx))
			continue;
		++subsequent_cx_location_key_count;
		const auto found = transition_totals.find(location_key);
		const CxFateLocationTally empty_transition;
		const CxFateLocationTally &transition =
			found == transition_totals.end()
				? empty_transition
				: found->second;
		const double scale = std::max({1., std::abs(location.weight),
									 std::abs(transition.weight)});
		if (transition.events != location.events ||
			std::abs(transition.weight - location.weight) >
				HighEnergyCxFateBalanceRelativeTolerance * scale)
			throw std::runtime_error(
				"Subsequent-CX transition tally does not close to fate location");
	}
	if (transition_totals.size() != subsequent_cx_location_key_count)
		throw std::runtime_error(
			"Subsequent-CX transition has an unmatched fate-location key");
	metadata << "quantity represented_D_neutrals_per_second\n"
			 << "high_energy_threshold_eV "
			 << std::setprecision(12)
			 << MCHighEnergyThresholdEV << '\n'
			 << "energy_definition post_CX_neutral_kinetic_energy\n"
			 << "spatial_index CX_triangle\n"
			 << "channel_file Sn_CX_D_product_by_channel_Tri.csv\n"
			 << "channel_definition last_cx_source_preserved_across_reaction_lineage\n"
			 << "fate_file CX_D_high_energy_fate_summary.csv\n"
			 << "fate_definition first_physical_or_transport_outcome_after_high_energy_CX\n"
			 << "fate_balance_error_definition created_minus_accounted\n"
			 << "fate_balance_writer_relative_tolerance "
			 << HighEnergyCxFateBalanceRelativeTolerance << '\n'
			 << "energy_resolved_fate_summary_file "
				<< "CX_D_birth_energy_first_fate_summary.csv\n"
			 << "energy_resolved_fate_spatial_file "
				<< "CX_D_birth_energy_first_fate_by_triangle.csv\n"
			 << "first_fate_location_file "
				<< "CX_D_birth_energy_first_fate_location_by_triangle.csv\n"
			 << "first_fate_location_definition "
				<< "birth_triangle_x_volume_fate_triangle_for_subsequent_CX_or_ionization\n"
			 << "first_fate_location_uncertainty_status "
				<< "point_estimate_no_history_covariance\n"
			 << "subsequent_cx_transition_file "
				<< "CX_D_subsequent_CX_transition.csv\n"
			 << "subsequent_cx_transition_definition "
				<< "previous_CX_birth_x_first_fate_triangle_x_next_CX_energy_x_turn_cosine\n"
			 << "subsequent_cx_pre_state_definition "
				<< "incoming_neutral_immediately_before_the_sampled_CX_collision\n"
			 << "subsequent_cx_post_state_definition "
				<< "new_neutral_immediately_after_the_sampled_CX_collision\n"
			 << "subsequent_cx_turn_cosine_definition "
				<< "dot_pre_post_velocity_over_speed_product\n"
			 << "subsequent_cx_turn_cosine_bins "
				<< CxSubsequentTurnBinCount << '\n'
			 << "subsequent_cx_direction_vector_definition "
				<< "weighted_mean_pre_and_post_unit_velocity_in_cylindrical_R_Z_phi_coordinates\n"
			 << "subsequent_cx_direction_delta_definition "
				<< "mean_post_unit_velocity_minus_mean_pre_unit_velocity\n"
			 << "subsequent_cx_transition_uncertainty_status "
				<< "point_estimate_no_history_covariance\n"
			 << "direction_resolved_fate_summary_file "
				<< "CX_D_birth_direction_first_fate_summary.csv\n"
			 << "direction_definition_parallel_pitch_cosine "
				<< "dot_v_B_over_speed_Bnorm_at_CX_birth\n"
			 << "direction_definition_poloidal_angle "
				<< "atan2_vZ_vR_degrees_at_CX_birth\n"
			 << "direction_definition_poloidal_speed_fraction "
				<< "sqrt_vR2_plus_vZ2_over_speed_at_CX_birth\n"
			 << "direction_uncertainty_unit independent_primary_history\n"
			 << "direction_high_energy_aggregate_definition "
				<< "within_history_sum_over_birth_energy_ge_threshold\n"
			 << "direction_fraction_variance_method "
				<< "stratified_delta_with_birth_fate_covariance\n"
			 << "direction_birth_distribution_covariance_status "
			 << "uncertain_cross_direction_bin_covariance_not_output\n"
			 << "neutral_neutral_process_definition "
			 << "collisions_after_CX_birth_before_first_fate\n"
			 << "neutral_neutral_process_partners D_or_D2\n"
			 << "neutral_neutral_energy_change_definition "
			 << "sum_post_minus_pre_test_particle_kinetic_energy_eV\n"
			 << "neutral_neutral_process_uncertainty_status "
			 << "point_estimate_no_history_covariance\n"
			 << "neutral_neutral_wall_lineage_requires_h5_schema 8\n"
			 << "energy_resolved_fate_definition "
				<< "post_CX_birth_energy_x_birth_triangle_x_first_fate\n"
			 << "energy_resolved_fate_requires_WallH5Level 2\n"
			 << "wall_h5_level " << WallH5Level << '\n'
			 << "history_sampling_file "
				<< "CX_D_history_sampling_summary.csv\n"
			 << "uncertainty_unit independent_primary_history\n"
			 << "sampling_stratum_definition "
				<< "primary_species_x_1000_plus_primary_source\n"
			 << "fraction_variance_method "
				<< "stratified_delta_with_birth_fate_covariance\n"
			 << "cx_generation_definition first_is_cx_count_1_subsequent_is_cx_count_ge_2\n"
			 << "first_generation_file Sn_CX_D_product_first_Tri\n"
			 << "subsequent_generation_file Sn_CX_D_product_subsequent_Tri\n"
			 << "first_generation_high_energy_file "
				<< "Sn_CX_D_product_first_highE_Tri\n"
			 << "subsequent_generation_high_energy_file "
				<< "Sn_CX_D_product_subsequent_highE_Tri\n"
			 << "energy_resolved_created_weight_s-1 "
			 << energy_resolved_created << '\n'
			 << "energy_resolved_high_created_weight_s-1 "
			 << energy_resolved_high_created << '\n'
			 << "all_product_created_weight_s-1 "
			 << all_product_created << '\n'
			 << "high_product_created_weight_s-1 "
			 << high_product_created << '\n'
			 << "first_product_created_weight_s-1 "
			 << first_product_created << '\n'
			 << "subsequent_product_created_weight_s-1 "
			 << subsequent_product_created << '\n'
			 << "first_high_product_created_weight_s-1 "
			 << first_high_product_created << '\n'
			 << "subsequent_high_product_created_weight_s-1 "
			 << subsequent_high_product_created << '\n'
			 << "energy_resolved_fate_edges_eV";
	for (const double edge : birth_energy_edges)
		metadata << ' ' << edge;
	metadata << '\n';
}

WallImpactEvent Particle::MakeWallImpactEvent(
	int wall_id, int surface_type, int surface_index,
	double energy_eV, double mu, double weight) const
{
	WallImpactEvent event;
	event.wall_id = wall_id;
	event.surface_type = surface_type;
	event.surface_index = surface_index;
	event.energy_eV = energy_eV;
	event.mu = mu;
	event.weight = weight;
	event.primary_source = static_cast<int>(primary_source_stratum_);
	event.primary_species = primary_species_;
	event.history_id = primary_history_id_;
	if (K_BenchmarkCore && WallH5Level == 0)
		return event;
	event.last_cx_source = last_cx_source_;
	event.has_last_cx = has_last_cx_;
	event.last_cx_triangle = last_cx_triangle_;
	event.last_cx_b2_i = last_cx_b2_i_;
	event.last_cx_b2_j = last_cx_b2_j_;
	event.last_cx_r = last_cx_r_;
	event.last_cx_z = last_cx_z_;
	event.last_cx_energy_before_eV = last_cx_energy_before_eV_;
	event.last_cx_energy_after_eV =
		last_cx_pending_ ? 1.5 * Tn_ : last_cx_energy_after_eV_;
	event.last_cx_local_ni_m3 = last_cx_local_ni_m3_;
	event.last_cx_local_Ti_eV = last_cx_local_Ti_eV_;
	event.path_length_from_last_cx_m = path_length_from_last_cx_m_;
	event.ionization_optical_depth_from_last_cx =
		ionization_optical_depth_from_last_cx_;
	event.surface_interactions_since_last_cx =
		has_last_cx_
			? static_cast<std::uint64_t>(std::max(
				  0, reflection_generation_ -
						 reflection_generation_at_last_cx_))
			: 0;
	event.charged_intermediate_since_last_cx =
		has_last_cx_ && charged_intermediate_since_last_cx_;
	event.neutral_neutral_collisions_since_last_cx =
		has_last_cx_ ? neutral_neutral_collisions_since_last_cx_ : 0;
	event.neutral_D_collisions_since_last_cx =
		has_last_cx_ ? neutral_D_collisions_since_last_cx_ : 0;
	event.neutral_D2_collisions_since_last_cx =
		has_last_cx_ ? neutral_D2_collisions_since_last_cx_ : 0;
	event.neutral_neutral_energy_change_since_last_cx_eV =
		has_last_cx_
			? neutral_neutral_energy_change_since_last_cx_eV_
			: 0.;
	event.neutral_neutral_abs_energy_change_since_last_cx_eV =
		has_last_cx_
			? neutral_neutral_abs_energy_change_since_last_cx_eV_
			: 0.;
	event.cx_count = cx_count_;
	return event;
}

bool Particle::RunLastCxLineageRegression()
{
	if (!skipImmediateSurfaceRehit(true, 0., 1., 1.) ||
		!skipImmediateSurfaceRehit(true, 0., 0., 1.) ||
		skipImmediateSurfaceRehit(true, 0., -1., 1.) ||
		skipImmediateSurfaceRehit(false, 0., 1., 1.) ||
		skipImmediateSurfaceRehit(true, 1.e-5, 1., 1.))
		return false;

	auto seed_last_cx = [](Particle &particle)
	{
		particle.Tn_ = 200.;
		particle.Weight_ = 1.;
		particle.Charge_ = 0;
		particle.boundary_start_ = 0;
		particle.fate_[0] = 1;
		particle.source_stratum_ = SourceStratum::IT;
		particle.primary_source_stratum_ = SourceStratum::IT;
		particle.primary_species_ = 3;
		particle.primary_history_id_ = 17;
		particle.has_last_cx_ = true;
		particle.last_cx_pending_ = false;
		particle.last_cx_source_ = 3;
		particle.last_cx_triangle_ = 11;
		particle.last_cx_b2_i_ = 2;
		particle.last_cx_b2_j_ = 3;
		particle.last_cx_energy_after_eV_ = 300.;
		particle.path_length_from_last_cx_m_ = 0.;
		particle.ionization_optical_depth_from_last_cx_ = 0.;
		particle.cx_count_ = 1;
		particle.cx_fate_pending_ = false;
		particle.high_energy_cx_fate_pending_ = false;
		particle.charged_intermediate_since_last_cx_ = false;
		particle.neutral_neutral_collisions_since_last_cx_ = 0;
		particle.neutral_D_collisions_since_last_cx_ = 0;
		particle.neutral_D2_collisions_since_last_cx_ = 0;
		particle.neutral_neutral_energy_change_since_last_cx_eV_ = 0.;
		particle.neutral_neutral_abs_energy_change_since_last_cx_eV_ = 0.;
		particle.D2p_origin_channel_ = 0;
		particle.split_depth_ = 0;
		particle.importance_region_ = -1;
		particle.ww_importance_ = 0.;
		particle.ww_region_ = -1;
		particle.in_additional_cell_ = false;
		particle.additional_cell_exit_tag_ = 0;
		particle.target_reemission_generation_ = -1;
		particle.distance_since_target_emission_ = 0.;
		particle.time_since_target_emission_ = 0.;
		particle.last_reflection_surface_type_ = -1;
		particle.last_reflection_surface_index_ = -1;
		particle.reflection_generation_ = 0;
		particle.reflection_generation_at_last_cx_ = 0;
	};
	auto is_direct = [](const WallImpactEvent &event)
	{
		return event.has_last_cx &&
			   event.surface_interactions_since_last_cx == 0 &&
			   !event.charged_intermediate_since_last_cx &&
			   event.neutral_neutral_collisions_since_last_cx == 0;
	};

	const double clipped_position[3] = {0., 0., 0.};
	const double stale_toroidal_position[3] = {0.1, 0., 1.e6};
	const double velocity[3] = {1., 0., 2.};
	const double expected_segment_length = std::sqrt(5.) * 0.1;
	if (std::abs(diagnosticSegmentLength(
			clipped_position, stale_toroidal_position, velocity, 0.1) -
			expected_segment_length) > 1.e-12)
		return false;

	auto direct_atom = std::make_unique<Particle>("D", Dmass, 1, 3);
	seed_last_cx(*direct_atom);
	if (!is_direct(direct_atom->MakeWallImpactEvent(
			0, 11, 0, 300., 0.5, 1.)))
		return false;

	auto surface_atom = std::make_unique<Particle>("D", Dmass, 1, 3);
	auto surface_molecule =
		std::make_unique<Particle>("D2", 2. * Dmass, 1, 4);
	seed_last_cx(*surface_atom);
	surface_molecule->Particlefrom(surface_atom.get(), 0.5, 0);
	surface_molecule->recordSurfaceInteractionForLineage(11, 4);
	surface_atom->Particlefrom(surface_molecule.get(), 2., 0);
	const WallImpactEvent surface_event = surface_atom->MakeWallImpactEvent(
		0, 11, 0, 300., 0.5, 1.);
	if (surface_event.surface_interactions_since_last_cx != 1 ||
		surface_event.charged_intermediate_since_last_cx ||
		is_direct(surface_event))
		return false;

	auto charged_atom = std::make_unique<Particle>("D", Dmass, 1, 3);
	auto charged_molecule =
		std::make_unique<Particle>("D2", 2. * Dmass, 1, 4);
	seed_last_cx(*charged_atom);
	charged_molecule->Particlefrom(charged_atom.get(), 0.5, 1);
	charged_molecule->markChargedIntermediateSinceLastCx();
	charged_atom->Particlefrom(charged_molecule.get(), 2., 0);
	const WallImpactEvent charged_event = charged_atom->MakeWallImpactEvent(
		0, 11, 0, 300., 0.5, 1.);
	if (charged_event.surface_interactions_since_last_cx != 0 ||
		!charged_event.charged_intermediate_since_last_cx ||
		is_direct(charged_event))
		return false;

	auto neutral_collision_atom =
		std::make_unique<Particle>("D", Dmass, 1, 3);
	seed_last_cx(*neutral_collision_atom);
	neutral_collision_atom->recordNeutralNeutralCollisionSinceLastCx(
		1, 300., 225.);
	neutral_collision_atom->recordNeutralNeutralCollisionSinceLastCx(
		2, 225., 250.);
	const WallImpactEvent neutral_collision_event =
		neutral_collision_atom->MakeWallImpactEvent(
			0, 11, 0, 250., 0.5, 1.);
	if (neutral_collision_event.neutral_neutral_collisions_since_last_cx != 2 ||
		neutral_collision_event.neutral_D_collisions_since_last_cx != 1 ||
		neutral_collision_event.neutral_D2_collisions_since_last_cx != 1 ||
		std::abs(
			neutral_collision_event
				.neutral_neutral_energy_change_since_last_cx_eV + 50.) >
			1.e-12 ||
		std::abs(
			neutral_collision_event
				.neutral_neutral_abs_energy_change_since_last_cx_eV - 100.) >
			1.e-12 ||
		is_direct(neutral_collision_event))
		return false;

	const std::array<double, 3> exact_weights{{2., 3., 5.}};
	const std::vector<double> energy_edges = cxBirthEnergyEdgesEV();
	const std::vector<double> expected_energy_edges{
		0., 20., 50., 100., 150., 216., 300., 500., 1000.,
		2000., 5000., std::numeric_limits<double>::infinity()};
	if (MCHighEnergyThresholdEV != 216. ||
		energy_edges != expected_energy_edges)
		return false;
	const int threshold_bin =
		cxBirthEnergyBin(MCHighEnergyThresholdEV);
	if (energy_edges[threshold_bin] != MCHighEnergyThresholdEV ||
		cxBirthEnergyBin(0.) != 0 ||
		cxBirthEnergyBin(std::nextafter(
			MCHighEnergyThresholdEV, 0.)) != threshold_bin - 1 ||
		cxBirthEnergyBin(MCHighEnergyThresholdEV * 10.) <
			threshold_bin)
		return false;

	const HighEnergyCxFateBalance exact_balance =
		calculateHighEnergyCxFateBalance(
			10., exact_weights, "regression-exact");
	if (exact_balance.resolved_weight != 10. ||
		exact_balance.unresolved_weight != 0. ||
		exact_balance.balance_error != 0.)
		return false;

	const std::array<double, 3> under_weights{{2., 1., 3.}};
	const HighEnergyCxFateBalance under_balance =
		calculateHighEnergyCxFateBalance(
			10., under_weights, "regression-under");
	if (under_balance.resolved_weight != 6. ||
		under_balance.unresolved_weight != 4. ||
		under_balance.accounted_weight != 10. ||
		under_balance.balance_error != 0.)
		return false;

	const std::array<double, 2> roundoff_weights{{4., 5.9999999995}};
	const HighEnergyCxFateBalance roundoff_balance =
		calculateHighEnergyCxFateBalance(
			10., roundoff_weights, "regression-roundoff");
	if (roundoff_balance.unresolved_weight != 0. ||
		roundoff_balance.balance_error <= 0. ||
		roundoff_balance.balance_error >
			HighEnergyCxFateBalanceRelativeTolerance * 10.)
		return false;

	CxCombinedHistoryMoments toy_birth;
	CxCombinedFateHistoryMoments toy_fate;
	const CxHistoryScoreMoments toy_birth_stratum_1{3, 6., 14.};
	const CxHistoryFateMoments toy_fate_stratum_1{
		{2, 3., 5.}, 8.};
	const CxHistoryScoreMoments toy_birth_stratum_2{2, 2., 2.5};
	const CxHistoryFateMoments toy_fate_stratum_2{
		{2, 1., 0.5}, 1.};
	accumulateCxHistoryScoreMoments(
		toy_birth, 3, toy_birth_stratum_1, "regression birth");
	accumulateCxHistoryScoreMoments(
		toy_birth, 2, toy_birth_stratum_2, "regression birth");
	accumulateCxHistoryFateMoments(
		toy_fate, 3, toy_birth_stratum_1,
		toy_fate_stratum_1, "regression fate");
	accumulateCxHistoryFateMoments(
		toy_fate, 2, toy_birth_stratum_2,
		toy_fate_stratum_2, "regression fate");
	const double toy_fraction_variance = cxFateFractionVariance(
		toy_birth, toy_fate, 8., 0.5, "regression toy");
	if (!toy_birth.valid || !toy_fate.score.valid ||
		toy_birth.history_count != 5 ||
		toy_fate.score.history_count != 5 ||
		toy_birth.nonzero_histories != 5 ||
		toy_fate.score.nonzero_histories != 4 ||
		std::abs(toy_birth.sum - 8.) > 1.e-14 ||
		std::abs(toy_fate.score.sum - 4.) > 1.e-14 ||
		std::abs(toy_birth.variance_of_sum - 4.) > 1.e-14 ||
		std::abs(toy_fate.score.variance_of_sum - 3.) > 1.e-14 ||
		std::abs(toy_fate.covariance_of_sums - 3.) > 1.e-14 ||
		std::abs(toy_fraction_variance - 1. / 64.) > 1.e-14)
		return false;
	CxCombinedHistoryMoments invalid_toy;
	accumulateCxHistoryScoreMoments(
		invalid_toy, 1, {1, 1., 1.}, "regression singleton");
	if (invalid_toy.valid)
		return false;

	bool rejected_overresolved_balance = false;
	try
	{
		const std::array<double, 3> over_weights{{4., 4., 4.}};
		(void)calculateHighEnergyCxFateBalance(
			10., over_weights, "regression-over");
	}
	catch (const std::runtime_error &)
	{
		rejected_overresolved_balance = true;
	}
	if (!rejected_overresolved_balance ||
		cxSignedUnitBin(-1., 16) != 0 ||
		cxSignedUnitBin(1., 16) != 15 ||
		cxUnitBin(0., 10) != 0 || cxUnitBin(1., 10) != 9 ||
		cxPoloidalAngleBin(-CxDirectionPi, 24) != 0 ||
		cxPoloidalAngleBin(0., 24) != 12 ||
		cxPoloidalAngleBin(CxDirectionPi, 24) != 0)
		return false;

	auto direction_atom = std::make_unique<Particle>("D", Dmass, 1, 3);
	direction_atom->last_cx_pitch_bin_ = 4;
	direction_atom->last_cx_poloidal_angle_bin_ = 7;
	direction_atom->last_cx_poloidal_fraction_bin_ = 3;
	CxBirthTally::DirectionHistogram histogram;
	direction_atom->addLastCxDirectionToTally(histogram, 2.5);
	if (histogram.pitch_events[4] != 1 ||
		histogram.pitch_weight[4] != 2.5 ||
		histogram.poloidal_angle_events[7] != 1 ||
		histogram.poloidal_angle_weight[7] != 2.5 ||
		histogram.poloidal_fraction_events[3] != 1 ||
		histogram.poloidal_fraction_weight[3] != 2.5)
		return false;
	return true;
}

int Particle::D2pOriginChannel() const { return D2p_origin_channel_; }

void Particle::setD2pOriginChannel(int channel) { D2p_origin_channel_ = channel; }

void Particle::setPar(string particle_name, double mass, int Charge)
{
	name_ = particle_name;
	mass_ = mass;
	Charge_ = Charge;
	Zone_ = 0;
}

void Particle::Dump_Flux()
{
	ofstream out;
	string pathout;

	/*pathout = Outputpath + name_ + "_" + "Flux_Grid.txt";
	out.open(pathout);
	for (int i = 0; i < num_GridBoundry; i++)
		out << Flux_GridBoundry[i][0] << '\t' << Flux_GridBoundry[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "Flux_PFR.txt";
	out.open(pathout);
	for (int i = 0; i < num_PFRBoundry; i++)
		out << Flux_PFRBoundry[i][0] << '\t' << Flux_PFRBoundry[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "Flux_Core.txt";
	out.open(pathout);
	for (int i = 0; i < num_CoreBoundry; i++)
		out << Flux_CoreBoundry[i][0] << '\t' << Flux_CoreBoundry[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "Flux_Target_l.txt";
	out.open(pathout);
	for (int i = 0; i < radialLastIndex(); i++)
		out << Flux_Target_l[i][0] << '\t' << Flux_Target_l[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "Flux_Target_r.txt";
	out.open(pathout);
	for (int i = 0; i < radialLastIndex(); i++)
		out << Flux_Target_r[i][0] << '\t' << Flux_Target_r[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "EneFlux_Grid.txt";
	out.open(pathout);
	for (int i = 0; i < num_GridBoundry; i++)
		out << EneFlux_GridBoundry[i][0] << '\t' << EneFlux_GridBoundry[i][1]
			<< endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "EneFlux_PFR.txt";
	out.open(pathout);
	for (int i = 0; i < num_PFRBoundry; i++)
		out << EneFlux_PFRBoundry[i][0] << '\t' << EneFlux_PFRBoundry[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "EneFlux_Core.txt";
	out.open(pathout);
	for (int i = 0; i < num_CoreBoundry; i++)
		out << EneFlux_CoreBoundry[i][0] << '\t' << EneFlux_CoreBoundry[i][1]
			<< endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "EneFlux_Target_l.txt";
	out.open(pathout);
	for (int i = 0; i < radialLastIndex(); i++)
		out << EneFlux_Target_l[i][0] << '\t' << EneFlux_Target_l[i][1] << endl;
	out.close();

	pathout = Outputpath + name_ + "_" + "EneFlux_Target_r.txt";
	out.open(pathout);
	for (int i = 0; i < radialLastIndex(); i++)
		out << EneFlux_Target_r[i][0] << '\t' << EneFlux_Target_r[i][1] << endl;
	out.close();*/
	FluxOutput();
	WriteTransportLossSummary();
	if (OutputMode == "legacy_full")
		FT_.write_H5(Outputpath + name_ + "_FluxZone.h5");
}

void Particle::WriteTransportLossSummary() const
{
	const string pathout =
		Outputpath + name_ + "_" + "transport_loss_summary.csv";
	ofstream out(pathout);
	out << "species,loss_type,events,weight_s-1\n";
	out << name_ << ",neutral_stalled," << neutral_stall_loss_events_ << "," << neutral_stall_loss_weight_ << "\n";
	out << name_ << ",core_loss," << core_loss_events_ << "," << core_loss_weight_ << "\n";
	out << name_ << ",neutral_launch_outside," << neutral_launch_outside_loss_events_ << "," << neutral_launch_outside_loss_weight_ << "\n";
	out << name_ << ",caltrace_lost," << caltrace_lost_loss_events_ << "," << caltrace_lost_loss_weight_ << "\n";
	out << name_ << ",caltrace_invalid," << caltrace_invalid_loss_events_ << "," << caltrace_invalid_loss_weight_ << "\n";
	out << name_ << ",wall_nearest_fallback," << wall_nearest_fallback_events_ << "," << wall_nearest_fallback_weight_ << "\n";
	out << name_ << ",additional_cell_exit," << additional_cell_exit_events_ << "," << additional_cell_exit_weight_ << "\n";
	out << name_ << ",additional_cell_reentry," << additional_cell_reentry_events_ << "," << additional_cell_reentry_weight_ << "\n";
	out << name_ << ",additional_cell_wall," << additional_cell_wall_events_ << "," << additional_cell_wall_weight_ << "\n";
	out << name_ << ",additional_cell_target," << additional_cell_target_events_ << "," << additional_cell_target_weight_ << "\n";
	out << name_ << ",additional_cell_no_hit," << additional_cell_no_hit_loss_events_ << "," << additional_cell_no_hit_loss_weight_ << "\n";
	out << name_ << ",additional_cell_open_escape," << additional_cell_open_escape_events_ << "," << additional_cell_open_escape_weight_ << "\n";
	out << name_ << ",elastic_h0_sample," << elastic_h0_sample_events_ << "," << elastic_h0_sample_weight_ << "\n";
	out << name_ << ",elastic_h0_refined_bracket," << elastic_h0_refined_bracket_events_ << "," << elastic_h0_refined_bracket_weight_ << "\n";
	out << name_ << ",elastic_h0_fallback," << elastic_h0_fallback_events_ << "," << elastic_h0_fallback_weight_ << "\n";
}

void Particle::WriteTrackLengthEstimatorAudit(const string &path) const
{
	ofstream out(path);
	if (!out)
		throw std::runtime_error("Cannot write track-length estimator audit");
	out << std::setprecision(17)
		<< "species,region,segments,geometric_segments,"
		   "kinematic_mismatch_segments,represented_segment_weight,"
		   "primary_particle_seconds,poloidal_ds_over_v_particle_seconds,"
		   "closure_valid_primary_particle_seconds,"
		   "closure_valid_poloidal_ds_over_v_particle_seconds,"
		   "mismatch_primary_particle_seconds,"
		   "weighted_absolute_time_difference,"
		   "relative_difference_on_closure_valid_segments,"
		   "mismatch_primary_fraction,maximum_relative_time_difference\n";
	const char *labels[] = {"B2_mapped", "outside_B2", "unclassified"};
	TrackLengthEstimatorAudit total;
	auto add = [](TrackLengthEstimatorAudit &sum,
				  const TrackLengthEstimatorAudit &value)
	{
		sum.segments += value.segments;
		sum.geometric_segments += value.geometric_segments;
		sum.kinematic_mismatch_segments += value.kinematic_mismatch_segments;
		sum.represented_segment_weight += value.represented_segment_weight;
		sum.primary_particle_seconds += value.primary_particle_seconds;
		sum.geometric_particle_seconds += value.geometric_particle_seconds;
		sum.closure_valid_primary_particle_seconds +=
			value.closure_valid_primary_particle_seconds;
		sum.closure_valid_geometric_particle_seconds +=
			value.closure_valid_geometric_particle_seconds;
		sum.mismatch_primary_particle_seconds +=
			value.mismatch_primary_particle_seconds;
		sum.weighted_absolute_time_difference +=
			value.weighted_absolute_time_difference;
		sum.maximum_relative_time_difference = std::max(
			sum.maximum_relative_time_difference,
			value.maximum_relative_time_difference);
	};
	auto write = [&](const char *label, const TrackLengthEstimatorAudit &audit)
	{
		const double relative_difference =
			audit.closure_valid_primary_particle_seconds != 0.
				? audit.closure_valid_geometric_particle_seconds /
					  audit.closure_valid_primary_particle_seconds - 1.
				: 0.;
		const double mismatch_fraction =
			audit.primary_particle_seconds != 0.
				? audit.mismatch_primary_particle_seconds /
					  audit.primary_particle_seconds
				: 0.;
		out << name_ << ',' << label << ',' << audit.segments << ','
			<< audit.geometric_segments << ','
			<< audit.kinematic_mismatch_segments << ','
			<< audit.represented_segment_weight << ','
			<< audit.primary_particle_seconds << ','
			<< audit.geometric_particle_seconds << ','
			<< audit.closure_valid_primary_particle_seconds << ','
			<< audit.closure_valid_geometric_particle_seconds << ','
			<< audit.mismatch_primary_particle_seconds << ','
			<< audit.weighted_absolute_time_difference << ','
			<< relative_difference << ',' << mismatch_fraction << ','
			<< audit.maximum_relative_time_difference << '\n';
	};
	for (std::size_t region = 0; region < trackLengthEstimatorAudit_.size(); ++region)
	{
		write(labels[region], trackLengthEstimatorAudit_[region]);
		add(total, trackLengthEstimatorAudit_[region]);
	}
	write("all", total);
	out.close();
	if (!out)
		throw std::runtime_error("Failed writing track-length estimator audit");
}

double Particle::sourceWall(int i) { return sourceWall_[i]; }

void Particle::divimp_Ti(double step_dt)
{
	if (Charge_ == 0)
	{
		return;
	}
	double b;
	static double u, u5_2, u3_2, u2;
	u = mass_ / (mass_ + Dmass);
	/*if (K_back == 1)
		u = mass_ / (mass_ + Hmass);
	if (K_back == 2)
		u = mass_ / (mass_ + Dmass);
	if (K_back == 3)
		u = mass_ / (mass_ + Tmass);*/
	u2 = pow(u, 2.0);
	u5_2 = pow(u, 2.5);
	u3_2 = pow(u, 1.5);

	int i, j, q;
	double dv;
	i = XY_[0];
	j = XY_[1];
	q = Charge_;

	b = -3.0 * (1.0 - u - 5.0 * 1.414 * q * q * (1.1 * u5_2 - 0.35 * u3_2)) /
		(2.6 - 2.0 * u + 5.4 * u2);
	if (Btor[i][j] == 0.)
		return;
	dv = b * dTip[i][j] * qe / mass_ * step_dt * fabs(Bpol[i][j] / Btor[i][j]);
	Vlog << dv << endl;
	V_Charge_[3] += dv;
}

void Particle::divimp_F(double step_dt)
{
	if (Charge_ == 0)
	{
		return;
	}
	int i, j, q;
	i = XY_[0];
	j = XY_[1];
	q = Charge_;
	double ts1, lnA;
	lnA = 15.0;
	double background_ion_density = n_D_1[i][j];
	if (i >= 0 && i < static_cast<int>(n_T_1.size()) &&
		j >= 0 && j < static_cast<int>(n_T_1[i].size()))
		background_ion_density += n_T_1[i][j];
	if (background_ion_density <= 0.)
		return;
	ts1 = mass_ * 6.02e26 * Ti[i][j] * sqrt(Ti[i][j] / (Dmass * 6.02e26)) /
		  (6.8 * 1e4 * (1.0 + Dmass / mass_) * background_ion_density * 1e-18 * lnA);
	/*if (K_back == 1)
		ts1 = mass_ * 6.02e26 * Ti[i][j] * sqrt(Ti[i][j] / (Hmass * 6.02e26)) /
			  (6.8 * 1e4 * (1.0 + Hmass / mass_) * ni[i][j] * 1e-18 * lnA);
	if (K_back == 2)
		ts1 = mass_ * 6.02e26 * Ti[i][j] * sqrt(Ti[i][j] / (Dmass * 6.02e26)) /
			  (6.8 * 1e4 * (1.0 + Dmass / mass_) * ni[i][j] * 1e-18 * lnA);
	if (K_back == 3)
		ts1 = mass_ * 6.02e26 * Ti[i][j] * sqrt(Ti[i][j] / (Tmass * 6.02e26)) /
			  (6.8 * 1e4 * (1.0 + Tmass / mass_) * ni[i][j] * 1e-18 * lnA);*/
	double ts2;
	ts2 = ts1 / q / q;
	double dv;
	// dv = (vp[i][j] - p->vx) / ts2;
	if (!std::isfinite(ts2) || ts2 <= 0.)
		return;
	const double relax = 1. - std::exp(-step_dt / ts2);
	dv = (ua_D_1[i][j] - V_Charge_[3]) * relax;
	Vlog << dv << ' ';
	V_Charge_[3] += dv;
}

void Particle::divimp_E(double step_dt)
{
	int i, j, q;
	i = XY_[0];
	j = XY_[1];
	q = Charge_;
	if (Btor[i][j] == 0.)
		return;
	V_Charge_[3] +=
		Charge_ * qe * Epol[i][j] / mass_ * step_dt * Bpol[i][j] / Btor[i][j];
}

void Particle::divimp_drift_E(double step_dt)
{
	int i, j;
	double vdp;
	double vdr;
	if (Charge_ == 0)
	{
		return;
	}
	i = XY_[0];
	j = XY_[1];

	// 电势问题
	// 取-1.0
	vdp = vdEp[i][j];
	vdr = vdEr[i][j];

	/*pull_mode*/
	/*
	0:epx[i][j]
	1:p->epx
	*/

	X_new_[0] += vdp * step_dt * epx[i][j];
	X_new_[1] += vdp * step_dt * epy[i][j];
	X_new_[0] += vdr * step_dt * erx[i][j];
	X_new_[1] += vdr * step_dt * ery[i][j];
}

void Particle::divimp_anomalous_diffusion()
{
	if (Charge_ == 0)
	{
		return;
	}
	int i, j;
	int Nt;
	double d;
	double dx, dy;
	double dx31, dx42, dy31, dy42;
	double ex, ey;
	double Dan;
	if (K_dn == 2)
	{
		if (XY_[0] < 25 || XY_[0] > 72)
			Dan = 0.3;
		else
			Dan = Dn[XY_[1]];
	}
	else if (K_dn == 1)
		Dan = 0.3;
	double rand_g;
	i = XY_[0];
	j = XY_[1];
	Nt = N_poloidal;
	if (i == 1 || i == Nt - 2)
	{
		return;
	}

	d = sqrt(2.0 * Dan * dt);
	rand_g = Tools::Random();
	if (rand_g > 0.5)
	{
		rand_g = 1.0;
	}
	else
	{
		rand_g = -1.0;
	}
	// rand_g = 1.0;
	// if (i == 0 || i == 1 || i == Nt - 2 || i == Nt - 1)
	// if (i == 0 || i == Nt - 1)
	//{
	//	dx31 = crx3[i][j] - crx1[i][j];
	//	dy31 = cry3[i][j] - cry1[i][j];
	//	dx42 = crx4[i][j] - crx2[i][j];
	//	dy42 = cry4[i][j] - cry2[i][j];
	//	dx = (dx31 + dx42) / 2.0;
	//	dy = (dy31 + dy42) / 2.0;
	//	ex = dx / sqrt(dx*dx + dy*dy);
	//	ey = dy / sqrt(dx*dx + dy*dy);
	//	dx = d*rand_g*ex;
	//	dy = d*rand_g*ey;
	//	p->x = p->x + dx;
	//	p->y = p->y + dy;
	// }
	// else
	//{
	//	dx = d*rand_g*erx[i][j];
	//	dy = d*rand_g*ery[i][j];
	//	p->x = p->x + dx;
	//	p->y = p->y + dy;
	// }
	dx = d * rand_g * erx[i][j];
	dy = d * rand_g * ery[i][j];
	X_new_[0] += dx;
	X_new_[1] += dy;
}

void Particle::Dump_array_2D(string type, string coll, int Charge)
{
	ofstream out;
	string pathout;
	for (int k = 0; k < Num_array_ + 1; k++)
	{
		if (coll != "n" && coll != "T")
			pathout = Outputpath + type + "_" + coll + "_" + name_ + "_" + to_string(Charge) + "_" + to_string(k);
		else
			pathout = Outputpath + type + "_" + name_ + "_" + to_string(Charge) + "_" + to_string(k);

		out.open(pathout);
		if (type == "n")
		{
			for (int i = 0; i < N_poloidal; i++)
			{
				for (int j = 0; j < N_radial; j++)
					out << Sum_n_array_[i][j][Charge][k] << "\t";
				out << '\n';
			}
			out.close();
		}
	}
}

void Particle::Dump_2D(string type, string coll, int Charge)
{
	ofstream out;
	string pathout;
	if (coll != "n" && coll != "T")
		pathout = Outputpath + type + "_" + coll + "_" + name_ + "_" + to_string(Charge);
	else
		pathout = Outputpath + type + "_" + name_ + "_" + to_string(Charge);
	out.open(pathout);
	out << std::setprecision(17);

	if (type == "n")
	{
		for (int i = 0; i < N_poloidal; i++)
		{
			for (int j = 0; j < N_radial; j++)
				out << n_[i][j][Charge] << "\t";
			out << '\n';
		}
		out.close();
		return;
	}
	if (type == "T")
	{
		for (int i = 0; i < N_poloidal; i++)
		{
			for (int j = 0; j < N_radial; j++)
				out << T_[i][j][Charge] << "\t";
			out << '\n';
		}
		out.close();
		return;
	}
	if (type == "E")
	{
		for (int i = 0; i < N_poloidal; i++)
		{
			for (int j = 0; j < N_radial; j++)
				out << E_[i][j][Charge] << "\t";
			out << '\n';
		}
		out.close();
		return;
	}
	if (type == "Sn")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutSn(out);
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutSn(out);
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutSn(out);
			return;
		}
		if (coll == "CXDT")
		{
			CX_DT_[Charge].OutSn(out);
			return;
		}
		if (coll == "Ela")
		{
			Ela_[Charge].OutSn(out);
			return;
		}
		if (coll == "Mar")
		{
			MAR_[Charge].OutSn(out);
			return;
		}
		if (coll == "Diss1")
		{
			Diss1_[Charge].OutSn(out);
			return;
		}
		if (coll == "Diss2")
		{
			Diss2_[Charge].OutSn(out);
			return;
		}
		if (coll == "Diss3")
		{
			Diss3_[Charge].OutSn(out);
			return;
		}
		if (coll == "DS1")
		{
			DS_[Charge][0].OutSn(out);
			return;
		}
		if (coll == "DS2")
		{
			DS_[Charge][1].OutSn(out);
			return;
		}
		if (coll == "DS3")
		{
			DS_[Charge][2].OutSn(out);
			return;
		}
		if (coll == "DS4")
		{
			DS_[Charge][3].OutSn(out);
			return;
		}
		out.close();
		return;
	}
	if (type == "Smu")
	{
		if (coll == "Ion")
			Ion_[Charge].OutSmu(out);
		if (coll == "Rec")
			Rec_[Charge].OutSmu(out);
		if (coll == "CX")
			CX_[Charge].OutSmu(out);
		if (coll == "CXDT")
			CX_DT_[Charge].OutSmu(out);
		if (coll == "Ela")
			Ela_[Charge].OutSmu(out);
	}
	if (type == "Smu1")
	{
		if (coll == "CX")
			CX_[Charge].OutSmu1(out);
	}
	if (type == "Smu2")
	{
		if (coll == "CX")
			CX_[Charge].OutSmu2(out);
	}
	if (type == "SE")
	{
		if (coll == "Ion")
			Ion_[Charge].OutSE(out);
		if (coll == "Rec")
			Rec_[Charge].OutSE(out);
		if (coll == "CX")
			CX_[Charge].OutSE(out);
		if (coll == "CXDT")
			CX_DT_[Charge].OutSE(out);
		if (coll == "Ela")
			Ela_[Charge].OutSE(out);
	}
	if (type == "SE_n")
	{
		if (coll == "Ion")
			Ion_[Charge].OutSE_n(out);
		if (coll == "Rec")
			Rec_[Charge].OutSE_n(out);
		if (coll == "CX")
			CX_[Charge].OutSE_n(out);
		if (coll == "CXDT")
			CX_DT_[Charge].OutSE_n(out);
		if (coll == "Ela")
			Ela_[Charge].OutSE_n(out);
	}
	if (type == "Pra")
	{
		if (coll == "Ion")
			Ion_[Charge].OutPra(out);
		if (coll == "Rec")
			Rec_[Charge].OutPra(out);
		if (coll == "CX")
			CX_[Charge].OutPra(out);
		if (coll == "DS3")
			DS_[Charge][2].OutPra(out);
	}
	/*for (int i = 0; i < N_poloidal; i++)
	{
			for (int j = 0; j < N_radial; j++)
					out << VarOut[i][j] << " ";
			out << endl;
	}*/
	out.close();
}

void Particle::Dump_Tri(string type, string coll, int Charge)
{
	ofstream out;
	string pathout;
	if (coll != "n" && coll != "T")
		pathout = Outputpath + type + "_" + coll + "_" + name_ + "_" + to_string(Charge) + "_Tri";
	else
		pathout = Outputpath + type + "_" + name_ + "_" + to_string(Charge) + "_Tri";
	out.open(pathout);

	if (type == "n")
	{
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			out << Tri_n_[i][Charge] << '\n';
		}
		out.close();
		return;
	}
	if (type == "T")
	{
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			out << Tri_T_[i][Charge] << '\n';
		}
		out.close();
		return;
	}
	if (type == "E")
	{
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			out << Tri_E_[i][Charge] << '\n';
		}
		out.close();
		return;
	}
	if (type == "Sn")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "CXDT")
		{
			CX_DT_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Ela")
		{
			Ela_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Mar")
		{
			MAR_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Diss1")
		{
			Diss1_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Diss2")
		{
			Diss2_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "Diss3")
		{
			Diss3_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "DS1")
		{
			DS_[Charge][0].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "DS2")
		{
			DS_[Charge][1].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "DS3")
		{
			DS_[Charge][2].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "DS4")
		{
			DS_[Charge][3].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H")
		{
			R_with_H_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H2")
		{
			R_with_H2_[Charge].OutSn_Tri(out);
			out.close();
			return;
		}
	}
	if (type == "Smu")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "CXDT")
		{
			CX_DT_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "Ela")
		{
			Ela_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H")
		{
			R_with_H_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H2")
		{
			R_with_H2_[Charge].OutSmu_Tri(out);
			out.close();
			return;
		}
	}
	if (type == "Smu1")
	{
		if (coll == "CX")
		{
			CX_[Charge].OutSmu1(out);
			out.close();
			return;
		}
	}
	if (type == "Smu2")
	{
		if (coll == "CX")
		{
			CX_[Charge].OutSmu2(out);
			out.close();
			return;
		}
	}
	if (type == "SE")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "CXDT")
		{
			CX_DT_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "Ela")
		{
			Ela_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H")
		{
			R_with_H_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
		if (coll == "R_with_H2")
		{
			R_with_H2_[Charge].OutSE_Tri(out);
			out.close();
			return;
		}
	}
	if (type == "SE_n")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutSE_n(out);
			out.close();
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutSE_n(out);
			out.close();
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutSE_n(out);
			out.close();
			return;
		}
		if (coll == "CXDT")
		{
			CX_DT_[Charge].OutSE_n(out);
			out.close();
			return;
		}
		if (coll == "Ela")
		{
			Ela_[Charge].OutSE_n(out);
			out.close();
			return;
		}
	}
	if (type == "Pra")
	{
		if (coll == "Ion")
		{
			Ion_[Charge].OutPra_Tri(out);
			out.close();
			return;
		}
		if (coll == "Rec")
		{
			Rec_[Charge].OutPra_Tri(out);
			out.close();
			return;
		}
		if (coll == "CX")
		{
			CX_[Charge].OutPra_Tri(out);
			out.close();
			return;
		}
		if (coll == "DS3")
		{
			DS_[Charge][2].OutPra_Tri(out);
			out.close();
			return;
		}
	}
	/*for (int i = 0; i < N_poloidal; i++)
	{
			for (int j = 0; j < N_radial; j++)
					out << VarOut[i][j] << " ";
			out << endl;
	}*/
}

/*void Particle::FluxCal_Grid()
{
	double i_x, i_y, res;
	for (int i = 0; i < num_CoreBoundry; i++)
		if (Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1],
								  CoreBoundry[i][0], CoreBoundry[i][1],
								  CoreBoundry[i + 1][0], CoreBoundry[i + 1][1],
								  &i_x, &i_y))
		{
			res = (CoreBoundry[i + 1][0] - CoreBoundry[i][0]) *
					  (X_[1] - CoreBoundry[i][1]) -
				  (CoreBoundry[i + 1][1] - CoreBoundry[i][1]) *
					  (X_[0] - CoreBoundry[i][0]);
			if (res < 0)
			{
				Flux_CoreBoundry[i][0] += Weight_ * NumPar_now;
				EneFlux_CoreBoundry[i][0] += Weight_ * NumPar_now * Tn_;
			}
			else if (res > 0)
			{
				Flux_CoreBoundry[i][1] += Weight_ * NumPar_now;
				EneFlux_CoreBoundry[i][1] += Weight_ * NumPar_now * Tn_;
			}
			else
			{
				res = (CoreBoundry[i + 1][0] - CoreBoundry[i][0]) *
						  (X_new_[1] - CoreBoundry[i][1]) -
					  (CoreBoundry[i + 1][1] - CoreBoundry[i][1]) *
						  (X_new_[0] - CoreBoundry[i][0]);
				if (res > 0)
				{
					Flux_CoreBoundry[i][0] += Weight_ * NumPar_now;
					EneFlux_CoreBoundry[i][0] += Weight_ * NumPar_now * Tn_;
				}
				else if (res < 0)
				{
					Flux_CoreBoundry[i][1] += Weight_ * NumPar_now;
					EneFlux_CoreBoundry[i][1] += Weight_ * NumPar_now * Tn_;
				}
			}
		}

	for (int i = 0; i < num_GridBoundry; i++)
		if (Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1],
								  GridBoundry[i][0], GridBoundry[i][1],
								  GridBoundry[i + 1][0], GridBoundry[i + 1][1],
								  &i_x, &i_y))
		{
			res = (GridBoundry[i + 1][0] - GridBoundry[i][0]) *
					  (X_[1] - GridBoundry[i][1]) -
				  (GridBoundry[i + 1][1] - GridBoundry[i][1]) *
					  (X_[0] - GridBoundry[i][0]);
			if (res < 0)
			{
				Flux_GridBoundry[i][1] += Weight_ * NumPar_now;
				EneFlux_GridBoundry[i][1] += Weight_ * NumPar_now * Tn_;
			}
			else if (res > 0)
			{
				Flux_GridBoundry[i][0] += Weight_ * NumPar_now;
				EneFlux_GridBoundry[i][0] += Weight_ * NumPar_now * Tn_;
			}
			else
			{
				res = (GridBoundry[i + 1][0] - GridBoundry[i][0]) *
						  (X_new_[1] - GridBoundry[i][1]) -
					  (GridBoundry[i + 1][1] - GridBoundry[i][1]) *
						  (X_new_[0] - GridBoundry[i][0]);
				if (res > 0)
				{
					Flux_GridBoundry[i][1] += Weight_ * NumPar_now;
					EneFlux_GridBoundry[i][1] += Weight_ * NumPar_now * Tn_;
				}
				else if (res < 0)
				{
					Flux_GridBoundry[i][0] += Weight_ * NumPar_now;
					EneFlux_GridBoundry[i][0] += Weight_ * NumPar_now * Tn_;
				}
			}
		}

	for (int i = 0; i < num_PFRBoundry; i++)
		if (Tools::get_line_intersection(X_[0], X_[1], X_new_[0], X_new_[1],
								  PFRBoundry[i][0], PFRBoundry[i][1],
								  PFRBoundry[i + 1][0], PFRBoundry[i + 1][1], &i_x,
								  &i_y))
		{
			res = (PFRBoundry[i + 1][0] - PFRBoundry[i][0]) *
					  (X_[1] - PFRBoundry[i][1]) -
				  (PFRBoundry[i + 1][1] - PFRBoundry[i][1]) *
					  (X_[0] - PFRBoundry[i][0]);
			if (res < 0)
			{
				Flux_PFRBoundry[i][0] += Weight_ * NumPar_now;
				EneFlux_PFRBoundry[i][0] += Weight_ * NumPar_now * Tn_;
			}
			else if (res > 0)
			{
				Flux_PFRBoundry[i][1] += Weight_ * NumPar_now;
				EneFlux_PFRBoundry[i][1] += Weight_ * NumPar_now * Tn_;
			}
			else
			{
				res = (PFRBoundry[i + 1][0] - PFRBoundry[i][0]) *
						  (X_new_[1] - PFRBoundry[i][1]) -
					  (PFRBoundry[i + 1][1] - PFRBoundry[i][1]) *
						  (X_new_[0] - PFRBoundry[i][0]);
				if (res > 0)
				{
					Flux_PFRBoundry[i][0] += Weight_ * NumPar_now;
					EneFlux_PFRBoundry[i][0] += Weight_ * NumPar_now * Tn_;
				}
				else if (res < 0)
				{
					Flux_PFRBoundry[i][1] += Weight_ * NumPar_now;
					EneFlux_PFRBoundry[i][1] += Weight_ * NumPar_now * Tn_;
				}
			}
		}
}*/

void Particle::FluxCal_Target()
{
}

void Particle::FluxOutput()
{
	ofstream out;
	string pathout;
	pathout = Outputpath + name_ + "_" + "n_Flux_Grid.txt";
	out.open(pathout);
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
		{
			out << i << "\t" << j << "\t";
			for (int k = 0; k < 4; k++)
				out << n_Flux_Grid_[fluxGridIndex(i, j, k)] << "\t";
			out << '\n';
		}
	}
	out.close();

	pathout = Outputpath + name_ + "_" + "T_Flux_Grid.txt";
	out.open(pathout);
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
		{
			out << i << "\t" << j << "\t";
			for (int k = 0; k < 4; k++)
				out << T_Flux_Grid_[fluxGridIndex(i, j, k)] << "\t";
			out << '\n';
		}
	}
	out.close();
}

void Particle::regression()
{
	X_[0] = GridIndex_old_ / N_radial;
	X_[0] = GridIndex_old_ % N_radial;
	Zone_ = Zone_old_;
}

void Particle::Find()
{
	GridIndex_old_ = XY_[0] * N_radial + XY_[1];
	int GridIndex_GRID;
	Zone_old_ = Zone_;
	double Z[250], Y[250];
	Point Start, End;
	int k = 0;
	int ifOK = 0;

	if (XY_[0] > 0 && XY_[0] < 97 && XY_[1] > 0 && XY_[1] < 37)
	{
		if (K_GRID)
		{
			if (Grid1.IfinIndex(XY_[0], XY_[1], X_new_[0], X_new_[1]))
			{
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				GridIndex_GRID = GridIndex_;
				// ifOK = 1;
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				// std::cout << 1;
				return;
			}
		}
		else
		{
			for (int i = 0; i < 4; i++)
			{
				Z[i] = Grid[XY_[0]][XY_[1]][i];
				Y[i] = Grid[XY_[0]][XY_[1]][i + 4];
			}
			Z[4] = Grid[XY_[0]][XY_[1]][0];
			Y[4] = Grid[XY_[0]][XY_[1]][0 + 4];
			if (IfinEdge(Z, Y, 4, X_new_[0], X_new_[1]))
			{
				// std::cout << "1";
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				return;
			}
		}
	}
	if (XY_[0] > 1 && XY_[0] < poloidalLastIndex() && XY_[1] > 1 && XY_[1] < radialLastIndex())
	{
		if (K_GRID)
		{
			int ifOK_GRID = 0;
			if (Grid1.IfinIndex(XY_[0], XY_[1], X_new_[0], X_new_[1]))
			{
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				GridIndex_GRID = GridIndex_;
				ifOK = 1;
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] + 1, XY_[1], X_new_[0], X_new_[1]))
				{
					XY_[0] += 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 2;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] - 1, XY_[1], X_new_[0], X_new_[1]))
				{
					XY_[0] -= 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 3;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0], XY_[1] + 1, X_new_[0], X_new_[1]))
				{
					XY_[1] += 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 4;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0], XY_[1] - 1, X_new_[0], X_new_[1]))
				{
					XY_[1] -= 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 5;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] + 1, XY_[1] + 1, X_new_[0], X_new_[1]))
				{
					XY_[0] += 1;
					XY_[1] += 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 2;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] + 1, XY_[1] - 1, X_new_[0], X_new_[1]))
				{
					XY_[0] += 1;
					XY_[1] -= 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 2;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] - 1, XY_[1] + 1, X_new_[0], X_new_[1]))
				{
					XY_[0] -= 1;
					XY_[1] += 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 2;
				}
			}

			if (!ifOK)
			{
				if (Grid1.IfinIndex(XY_[0] - 1, XY_[1] - 1, X_new_[0], X_new_[1]))
				{
					XY_[0] -= 1;
					XY_[1] -= 1;
					GridIndex_ = XY_[0] * N_radial + XY_[1];
					if (Charge_ > 0)
						Vchargefix();
					ifOK_GRID = 1;
					ifOK = 1;
					// std::cout << 2;
				}
			}

			if (ifOK == 1)
			{
				// std::cout << GridIndex_ << '\t';
				GridIndex_GRID = GridIndex_;
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				ifOK_GRID = 0;
				return;
			}
		}
		else
		{
			for (int i = 0; i < 4; i++)
			{
				Z[i] = Grid[XY_[0] + 1][XY_[1]][i];
				Y[i] = Grid[XY_[0] + 1][XY_[1]][i + 4];
			}
			Z[4] = Grid[XY_[0] + 1][XY_[1]][0];
			Y[4] = Grid[XY_[0] + 1][XY_[1]][0 + 4];
			if (IfinEdge(Z, Y, 4, X_new_[0], X_new_[1]))
			{
				// std::cout << "2" << endl;
				XY_[0] += 1;
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				if (Charge_ > 0)
					Vchargefix();
				if (GridIndex_ != GridIndex_GRID)
				{
					if (K_GRID)
						std::cerr << "error1\t" << GridIndex_ << GridIndex_GRID << endl;
				}
				// std::cout << GridIndex_ << endl;
				ifOK = 1;
			}

			if (ifOK)
			{
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				return;
			}
			for (int i = 0; i < 4; i++)
			{
				Z[i] = Grid[XY_[0] - 1][XY_[1]][i];
				Y[i] = Grid[XY_[0] - 1][XY_[1]][i + 4];
			}
			Z[4] = Grid[XY_[0] - 1][XY_[1]][0];
			Y[4] = Grid[XY_[0] - 1][XY_[1]][0 + 4];
			if (IfinEdge(Z, Y, 4, X_new_[0], X_new_[1]))
			{
				// std::cout << "3" << endl;
				XY_[0] -= 1;
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				if (Charge_ > 0)
					Vchargefix();
				if (GridIndex_ != GridIndex_GRID)
					if (K_GRID)
						std::cerr << "error2\t" << GridIndex_ << GridIndex_GRID << endl;
				// std::cout << GridIndex_ << endl;
				ifOK = 1;
			}
			if (ifOK)
			{
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				return;
			}
			for (int i = 0; i < 4; i++)
			{
				Z[i] = Grid[XY_[0]][XY_[1] + 1][i];
				Y[i] = Grid[XY_[0]][XY_[1] + 1][i + 4];
			}
			Z[4] = Grid[XY_[0]][XY_[1] + 1][0];
			Y[4] = Grid[XY_[0]][XY_[1] + 1][0 + 4];
			if (IfinEdge(Z, Y, 4, X_new_[0], X_new_[1]))
			{
				// std::cout << "4" << endl;
				XY_[1] += 1;
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				if (Charge_ > 0)
					Vchargefix();
				if (GridIndex_ != GridIndex_GRID)
					if (K_GRID)
						std::cerr << "error3\t" << GridIndex_ << GridIndex_GRID << endl;
				// std::cout << GridIndex_ << endl;
				ifOK = 1;
			}
			if (ifOK)
			{
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				return;
			}
			for (int i = 0; i < 4; i++)
			{
				Z[i] = Grid[XY_[0]][XY_[1] - 1][i];
				Y[i] = Grid[XY_[0]][XY_[1] - 1][i + 4];
			}
			Z[4] = Grid[XY_[0]][XY_[1] - 1][0];
			Y[4] = Grid[XY_[0]][XY_[1] - 1][0 + 4];
			if (IfinEdge(Z, Y, 4, X_new_[0], X_new_[1]))
			{
				// std::cout << "5" << endl;
				XY_[1] -= 1;
				GridIndex_ = XY_[0] * N_radial + XY_[1];
				if (Charge_ > 0)
					Vchargefix();
				if (GridIndex_ != GridIndex_GRID)
					if (K_GRID)
						std::cerr << "error4\t" << GridIndex_ << GridIndex_GRID << endl;
				// std::cout << GridIndex_ << endl;
				ifOK = 1;
			}

			if (ifOK)
			{
				if (XY_[1] >= N_radial / 2 && XY_[1] <= radialLastIndex())
					Zone_ = 3;
				else if (XY_[0] <= 24)
					Zone_ = 4;
				else if (XY_[0] <= 72)
					Zone_ = 2;
				else
					Zone_ = 5;
				return;
			}
		}
	}

	///
	for (int i = 25; i < 73; i++)
	{
		Z[k] = Grid[i][1][0];
		Y[k++] = Grid[i][1][4];
	}
	Z[k] = Z[0];
	Y[k] = Y[0];

	if (IfinEdge(Z, Y, k, X_new_[0], X_new_[1]))
	{
		Zone_ = 1;
		XY_[0] = -1;
		XY_[1] = -1;
		return;
	}

	k = 0;
	Start.PointIndex(25, 1);
	End.PointIndex(72, 18);
	Edge(Start.Index(), End.Index(), Z, Y, &k);
	if (IfinEdge(Z, Y, k, X_new_[0], X_new_[1]))
	{
		Zone_ = 2;
		if (ifOK)
		{
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (GridIndex_ != GridIndex_GRID)
				if (K_GRID)
					std::cerr << "error5\t" << GridIndex_ << GridIndex_GRID << endl;
			// std::cout << GridIndex_ << endl;
			if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
				Vchargefix();
			return;
		}
		XY_[0] = Xfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		Start.PointIndex(XY_[0], Start.Index()[1]);
		End.PointIndex(XY_[0], End.Index()[1]);
		XY_[1] = Yfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		// std::cout << GridIndex_ << endl;
		if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
			Vchargefix();
		return;
	}

	k = 0;
	Start.PointIndex(1, 19);
	End.PointIndex(poloidalLastIndex(), radialLastIndex());
	Edge(Start.Index(), End.Index(), Z, Y, &k);
	if (IfinEdge(Z, Y, k, X_new_[0], X_new_[1]))
	{
		Zone_ = 3;
		if (ifOK)
		{
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (GridIndex_ != GridIndex_GRID)
				if (K_GRID)
					std::cerr << "error6\t" << GridIndex_ << GridIndex_GRID << endl;
			// std::cout << GridIndex_ << endl;
			if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
				Vchargefix();
			return;
		}
		XY_[0] = Xfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		Start.PointIndex(XY_[0], Start.Index()[1]);
		End.PointIndex(XY_[0], End.Index()[1]);
		XY_[1] = Yfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		// std::cout << GridIndex_ << endl;
		if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
			Vchargefix();
		return;
	}

	k = 0;
	Start.PointIndex(1, 1);
	End.PointIndex(24, 18);
	Edge(Start.Index(), End.Index(), Z, Y, &k);
	if (IfinEdge(Z, Y, k, X_new_[0], X_new_[1]))
	{
		Zone_ = 4;
		if (ifOK)
		{
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (GridIndex_ != GridIndex_GRID)
				if (K_GRID)
					std::cerr << "error7\t" << GridIndex_ / N_radial << '\t' << GridIndex_GRID / N_radial << '\t' << GridIndex_ % N_radial << '\t' << GridIndex_GRID % N_radial << endl;
			// std::cout << GridIndex_ << endl;
			if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
				Vchargefix();
			return;
		}
		XY_[0] = Xfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		Start.PointIndex(XY_[0], Start.Index()[1]);
		End.PointIndex(XY_[0], End.Index()[1]);
		XY_[1] = Yfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		// std::cout << GridIndex_ << endl;
		if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
			Vchargefix();
		return;
	}

	k = 0;
	Start.PointIndex(73, 1);
	End.PointIndex(poloidalLastIndex(), N_radial / 2 - 1);
	Edge(Start.Index(), End.Index(), Z, Y, &k);
	if (IfinEdge(Z, Y, k, X_new_[0], X_new_[1]))
	{
		Zone_ = 5;
		if (ifOK)
		{
			GridIndex_ = XY_[0] * N_radial + XY_[1];
			if (GridIndex_ != GridIndex_GRID)
				if (K_GRID)
					std::cerr << "error8\t" << GridIndex_ << GridIndex_GRID << endl;
			// std::cout << GridIndex_ << endl;
			if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
				Vchargefix();
			return;
		}
		XY_[0] = Xfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		Start.PointIndex(XY_[0], Start.Index()[1]);
		End.PointIndex(XY_[0], End.Index()[1]);
		XY_[1] = Yfind(Start.Index(), End.Index(), X_new_[0], X_new_[1]);
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		// std::cout << GridIndex_ << endl;
		if (Charge_ > 0 && GridIndex_ != GridIndex_old_)
			Vchargefix();
		return;
	}

	/// judge if the particle is inside of the wall
	for (int i = 0; i <= Grid1.Wall_num(); i++)
	{
		Z[i] = Grid1.Wall(i, 0);
		Y[i] = Grid1.Wall(i, 1);
	}
	if (IfinEdge(Z, Y, Grid1.Wall_num(), X_new_[0], X_new_[1]))
	{
		Zone_ = 6;
		XY_[0] = -1;
		XY_[1] = -1;
		GridIndex_ = XY_[0] * N_radial + XY_[1];
	}
	else
	{
		Zone_ = 7;
		XY_[0] = -1;
		XY_[1] = -1;
		GridIndex_ = XY_[0] * N_radial + XY_[1];
		return;
	}
}

void Particle::setmass(double m) { mass_ = m; }

void Particle::setfate(int i, int FATE_temp, int sourcePar)
{
	if (FATE_temp == 5)
		RecordCxFate(HighEnergyCxFate::Ionization);
	if (i == 0 && FATE_temp == 1)
		recordLastCxStart(sourcePar);
	fate_[i] = FATE_temp;
	sourcePar_[i] = sourcePar;
	if (i == 0)
		for (int j = 0; j < 2; j++)
			sourceGrid_[j] = XY_[j];
}

void Particle::CalWeight1(int num)
{
	NumPar_sum_Grid_ = 0.;
	Recombin_counts_.clear();
	for (int i = 0; i < N_poloidal; i++)
		for (int j = 0; j < N_radial; j++)
		{
			NumPar_Grid_[i][j] = 0.;
			Weight_Grid_[i][j] = 0.;
		}

	Recombin_source_sum_ = 0.;
	Recombin_cdf_.clear();

	if (MeshMode == 1)
	{
		Recombin_counts_.assign(N_poloidal * N_radial, 0.);
		for (int i = 0; i < N_poloidal; i++)
		{
			for (int j = 0; j < N_radial; j++)
			{
				double ion_density = 0.;
				if (this == &H)
					ion_density = n_H_1[i][j];
				else if (this == &D)
					ion_density = n_D_1[i][j];
				else if (this == &T)
					ion_density = n_T_1[i][j];

				const double count = ion_density * Rec_[1].cs(i, j) * Volume[i][j];
				Recombin_counts_[i * N_radial + j] = count;
				NumPar_sum_Grid_ += count;
			}
		}

		buildCdf(Recombin_counts_, Recombin_cdf_, Recombin_source_sum_);
		if (NumPar_sum_Grid_ <= 0. || num <= 0)
			return;

		const double represented_particles = NumPar_sum_Grid_ / (double)num;
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
				if (Recombin_counts_[i * N_radial + j] > 0.)
				{
					NumPar_Grid_[i][j] = represented_particles;
					Weight_Grid_[i][j] = 1.;
				}
	}
	else if (MeshMode == 3)
	{
		Recombin_counts_.assign(Grid4.num_tris(), 0.);
		Tri_NumPar_Grid_.assign(Grid4.num_tris(), 0.);
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			if (!Grid4.if_in_plasmagrid(i))
				continue;

			const int a = Tri_B2_[i][0];
			const int b = Tri_B2_[i][1];
			double ion_density = 0.;
			if (this == &H)
				ion_density = n_H_1[a][b];
			else if (this == &D)
				ion_density = n_D_1[a][b];
			else if (this == &T)
				ion_density = n_T_1[a][b];

			const double count = ion_density * Rec_[1].cs(a, b) * Grid4.triVolume(i);
			Recombin_counts_[i] = count;
			NumPar_sum_Grid_ += count;
		}

		buildCdf(Recombin_counts_, Recombin_cdf_, Recombin_source_sum_);
		if (NumPar_sum_Grid_ <= 0. || num <= 0)
			return;

		const double represented_particles = NumPar_sum_Grid_ / (double)num;
		for (int i = 0; i < Grid4.num_tris(); i++)
		{
			if (Recombin_counts_[i] <= 0.)
				continue;

			Tri_NumPar_Grid_[i] = represented_particles;
			Weight_Grid_[Tri_B2_[i][0]][Tri_B2_[i][1]] = 1.;
		}
	}
}

void Particle::CalWeight2(std::vector<double> &NumPar, int num)
{
	NumPar_sum_Target_ = 0.;
	for (int i = 0; i < TargetCount(); i++)
	{
		NumPar_sum_Target_ += NumPar[i];
	}
	NumPar_Target_ = 0.;
	Weight_Target_ = 0.;

	if (NumPar_sum_Target_ <= 0. || num <= 0)
		return;

	const double represented_particles = NumPar_sum_Target_ / (double)num;
	NumPar_Target_ = represented_particles;
	Weight_Target_ = 1.;
}

void Edge(int Start[2], int End[2], double a[], double b[], int *k)
{
	a[*k] = Grid[Start[0]][Start[1]][0];
	b[(*k)++] = Grid[Start[0]][Start[1]][4];
	for (int i = Start[0]; i <= End[0]; i++)
	{
		a[*k] = Grid[i][Start[1]][1];
		b[(*k)++] = Grid[i][Start[1]][5];
	}
	for (int j = Start[1]; j <= End[1]; j++)
	{
		a[*k] = Grid[End[0]][j][2];
		b[(*k)++] = Grid[End[0]][j][6];
	}
	for (int i = End[0]; i >= Start[0]; i--)
	{
		a[*k] = Grid[i][End[1]][3];
		b[(*k)++] = Grid[i][End[1]][7];
	}
	for (int j = End[1]; j >= Start[1]; j--)
	{
		a[*k] = Grid[Start[0]][j][0];
		b[(*k)++] = Grid[Start[0]][j][4];
	}
	(*k)--;
}

bool IfinEdge(double a[], double b[], int k, double x, double y)
{
	int count = 0;
	double secx, secy;
	for (int i = 0; i < k; i++)
	{
		if (min(b[i], b[i + 1]) < y && max(b[i], b[i + 1]) > y)
		{
			if (max(a[i], a[i + 1]) < x)
			{
				count += 1;
			}
			else if (a[i] < x || a[i + 1] < x)
			{
				if (Tools::get_line_intersection(x, y, -1, y, a[i], b[i], a[i + 1], b[i + 1],
												 &secx, &secy))
					count += 1;
			}
		}
	}
	if (count % 2 == 1)
		return true;
	else
		return false;
}

int Xfind(int Start[], int End[], double x, double y)
{
	if (End[0] == Start[0])
		return Start[0];
	double a[250], b[250];
	int k = 0, Xmid[2] = {(End[0] + Start[0]) / 2, End[1]};
	Edge(Start, Xmid, a, b, &k);
	if (IfinEdge(a, b, k, x, y))
		End[0] = Xmid[0];
	else
		Start[0] = Xmid[0] + 1;
	return Xfind(Start, End, x, y);
}

int Yfind(int Start[], int End[], double x, double y)
{
	if (End[1] == Start[1])
		return Start[1];
	double a[250], b[250];
	int k = 0, Ymid[2] = {End[0], (End[1] + Start[1]) / 2};
	Edge(Start, Ymid, a, b, &k);
	if (IfinEdge(a, b, k, x, y))
		End[1] = Ymid[1];
	else
		Start[1] = Ymid[1] + 1;
	return Yfind(Start, End, x, y);
}

PartoPar::PartoPar() { ifstore_ = 0; }

bool PartoPar::ifstore() { return ifstore_; }

bool PartoPar::ifChange() { return ifChange_; }

void PartoPar::store(Particle *PP, double factor, Particle *QQ, std::vector<double> &V,
					 int SOURCE, int toCollPar, int Charge)
{
	toV_.push(V);
	toCollPar_.push(toCollPar);
	toSource_.push(SOURCE);
	PQ_.emplace();
	PQ_.back().Particlefrom(PP, factor, Charge);
	Q_.push(QQ);
	// Q_[Q_.size() - 1]->Particlefrom(PP, factor, Charge);
	// Q_[Q_.size() - 1]->setfate(0, SOURCE, toCollPar);
	if (K_test1)
	{
		std::cout << "CX Particle: " << Q_.back()->X(0) << ',' << Q_.back()->X(1) << '\t';
		std::cout << Q_.back()->X_new(0) << ',' << Q_.back()->X_new(1) << endl;
	}
	ifstore_ += 1;
}

void PartoPar::ParChange()
{
	if (ifstore_)
	{
		// std::cout << "Q.size()= " << Q_.size() << endl;
		while (!Q_.empty())
		{
			// std::cout << "Q_.size: " << Q_.size() << endl;
			Q_.front()->Particlefrom(&PQ_.front(), 1, PQ_.front().Charge());
			for (int i = 0; i < 3; i++)
				Q_.front()->SetV(i, toV_.front()[i]);
			// std::cout << toSource_.front() << '\t' << toCollPar_.front() << endl;
			Q_.front()->setfate(0, toSource_.front(), toCollPar_.front());
			if (toSource_.front() == 1 || toSource_.front() == 9)
				Q_.front()->CalTn();
			else
				Q_.front()->Init(6);

			if (K_test1)
			{
				std::cout << "before flight: " << Q_.front()->name() << ' ' << Q_.front()->X(0) << ' ' << Q_.front()->X(1) << ' ';
				std::cout << Q_.front()->X_new(0) << ' ' << Q_.front()->X_new(1) << ' ' << "Charge: " << Q_.front()->Charge() << endl;
			}

			Push(Q_.front());
			/// delete the Particle

			PQ_.pop();
			Q_.pop();
			toV_.pop();
			toCollPar_.pop();
			toSource_.pop();

			/*PQ_.shrink_to_fit();
			Q_.shrink_to_fit();
			toV_.shrink_to_fit();
			toCollPar_.shrink_to_fit();
			toSource_.shrink_to_fit();*/
		}
	}
	ifstore_ = 0;
}

void ParCollCar::initialize(int e_or_i, int num_trimesh)
{
	e_or_i_ = e_or_i;
	eirene_rate_ = nullptr;
	eirene_density_source_ = EireneDensitySource::None;
	eirene_argument_mode_ = EireneArgumentMode::ElectronDensityTemperature;
	eirene_scale_ = 1.0;
	for (int i = 0; i < N_poloidal; i++)
		for (int j = 0; j < N_radial; j++)
		{
			cs_[i][j] = 1.e-74;
		}
	Cor_cs_ = 0.;
	num_trimesh_ = num_trimesh;
	Tri_cs_.assign(num_trimesh_, 1.e-74);
	Tri_Sn_.assign(num_trimesh_, 0.);
	Tri_Smu_.assign(num_trimesh_, 0.);
	Tri_Smu_0_.assign(num_trimesh_, 0.);
	Tri_Smu_1_.assign(num_trimesh_, 0.);
	Tri_Smu_2_.assign(num_trimesh_, 0.);
	Tri_Smu1_.assign(num_trimesh_, 0.);
	Tri_Smu2_.assign(num_trimesh_, 0.);
	Tri_SE_.assign(num_trimesh_, 0.);
	Tri_Num_n_.assign(num_trimesh_, 0.);
	Tri_Num_n_TL_.assign(num_trimesh_, 0.);
	Num_n_TL_.assign(static_cast<std::size_t>(N_poloidal) * N_radial, 0.);
	Tri_Num_mu_TL_.assign(num_trimesh_, 0.);
	Tri_Num_E_TL_.assign(num_trimesh_, 0.);
	Num_mu_TL_.assign(static_cast<std::size_t>(N_poloidal) * N_radial, 0.);
	Num_E_TL_.assign(static_cast<std::size_t>(N_poloidal) * N_radial, 0.);
	Tri_Num_Ee_TL_.assign(num_trimesh_, 0.);
	Num_Ee_TL_.assign(static_cast<std::size_t>(N_poloidal) * N_radial, 0.);
	Tri_Num_mu_.assign(num_trimesh_, 0.);
	Tri_Num_mu_0_.assign(num_trimesh_, 0.);
	Tri_Num_mu_1_.assign(num_trimesh_, 0.);
	Tri_Num_mu_2_.assign(num_trimesh_, 0.);
	Tri_Num_mu1_.assign(num_trimesh_, 0.);
	Tri_Num_mu2_.assign(num_trimesh_, 0.);
	Tri_Num_E_.assign(num_trimesh_, 0.);
	Tri_Pra_.assign(num_trimesh_, 0.);
	Tri_crossSection.assign(num_trimesh_, 0.);
	Tri_SE_n_.assign(num_trimesh_, 0.);
	Tri_Num_E_n_.assign(num_trimesh_, 0.);
	V_relative_.resize(3);
}

/// @brief Calculate the cross-section of Charge exchange collision
/// @param ParColl data from ADAS database
/// @param Charge Charge of the particle who loss the electron
/// @param Par Particle who get the electron
/// @param cross_CX option of the cross-CX
void ParCollCar::ADASInput(ADAS *ParColl, int Charge, int Par, int cross_CX)
{
	if (ParColl == NULL)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				cs_[i][j] = 0;
			}
		return;
	}
	if (e_or_i_ == 1)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
			{
				if (Par == 2)
				{
					cs_[i][j] = ne[i][j] * ParColl->cal(Te[i][j], ne[i][j], Charge);
				}
				else if (Par == 3)
				{
					cs_[i][j] = ne[i][j] * ParColl->cal(Te[i][j], ne[i][j], Charge);
				}
				else
					cs_[i][j] = ne[i][j] * ParColl->cal(Te[i][j], ne[i][j], Charge);
				// cs_[i][j] = ne[i][j] * ParColl->cal(Te[i][j], ne[i][j], Charge);
			}
	}
	if (e_or_i_ == 2)
	{
		for (int i = 0; i < N_poloidal; i++)
		{
			for (int j = 0; j < N_radial; j++)
			{
				if (Par == 1)
				{
					cs_[i][j] = n_H_1[i][j] * ParColl->cal(Ti[i][j], n_H_1[i][j], Charge);
				}
				else if (Par == 2)
				{
					if (cross_CX == 1)
						cs_[i][j] = n_D_1[i][j] * ParColl->cal(Ti[i][j] / 2., n_D_1[i][j], Charge);
					else
						cs_[i][j] = n_D_1[i][j] * ParColl->cal(Ti[i][j], n_D_1[i][j], Charge);
				}
				else if (Par == 3)
				{
					if (cross_CX == 1)
						cs_[i][j] = n_T_1[i][j] * ParColl->cal(Ti[i][j] / 3., n_T_1[i][j], Charge);
					else
						cs_[i][j] = n_T_1[i][j] * ParColl->cal(Ti[i][j], n_T_1[i][j], Charge);
				}
				else
					std::cerr << "something is wrong here!" << endl;

				/*if (cross_CX == 1)
					cs_[i][j] /= Ratio_DT_Coll;*/
				// std::cout << cs_[i][j] << '\t';
				//  cs_[i][j] = ni[i][j] * ParColl->cal(Te[i][j], ne[i][j], Charge);
			}
			// std::cout << endl;
		}
	}
	Cor_cs_ = ne_core * ParColl->cal(Te_core, ne_core, Charge);
}

void ParCollCar::EIRENEInput(EIRENE *ParColl,
							 EireneDensitySource density_source,
							 EireneArgumentMode argument_mode,
							 double scale)
{
	eirene_rate_ = ParColl;
	eirene_density_source_ = ParColl == nullptr ? EireneDensitySource::None : density_source;
	eirene_argument_mode_ = argument_mode;
	eirene_scale_ = scale;
	if (ParColl == nullptr)
	{
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
				cs_[i][j] = 0.;
		std::fill(Tri_cs_.begin(), Tri_cs_.end(), 0.);
		Cor_cs_ = 0.;
		return;
	}
	switch (density_source)
	{
	case EireneDensitySource::HNeutralTri:
	case EireneDensitySource::H2NeutralTri:
	case EireneDensitySource::DNeutralTri:
	case EireneDensitySource::D2NeutralTri:
	case EireneDensitySource::TNeutralTri:
	case EireneDensitySource::T2NeutralTri:
		for (int tri = 0; tri < num_trimesh_; ++tri)
			Tri_cs_[tri] = eireneRateTri(tri);
		break;
	default:
		for (int i = 0; i < N_poloidal; i++)
			for (int j = 0; j < N_radial; j++)
				cs_[i][j] = eireneRate(i, j);
		SetCor_cs(EireneRate(ne_core, ne_core, Te_core));
		break;
	}
}

void ParCollCar::Setcs_now(double cs)
{
	cs_now_ = cs;
}

void ParCollCar::SetTrics_cs(std::vector<std::vector<int>> &Tri_b2)
{
	for (int i = 0; i < Tri_b2.size(); i++)
	{
		if (Tri_b2[i][0] != -1)
		{
			Tri_cs_[i] = cs_[Tri_b2[i][0]][Tri_b2[i][1]];
		}
	}
}

double ParCollCar::cs(int XY[3], double Zone)
{
	// std::cout << XY[0] <<
	if (Zone < 6 && Zone > 1)
	{
		return cs_[XY[0]][XY[1]];
	}
	if (Zone >= 6)
		return 1.e-74;
	if (Zone == 1)
		return Cor_cs_;
	else
		throw std::logic_error("Invalid Zone_ in cs()");
}

double ParCollCar::Cor_cs()
{
	return Cor_cs_;
}

double ParCollCar::cs(int i, int j)
{
	return cs_[i][j];
}

double ParCollCar::cs(int i)
{
	return Tri_cs_[i];
}

void ParCollCar::SetCor_cs(double Cor_cs)
{
	Cor_cs_ = Cor_cs;
}

double ParCollCar::cs_now()
{
	return cs_now_;
}

double ParCollCar::EireneRate(double density, double arg1, double arg2) const
{
	if (eirene_rate_ == nullptr || density <= 0.)
		return 0.;
	return eirene_scale_ * density * eirene_rate_->cal(arg1, arg2);
}

double ParCollCar::eireneDensity(int i, int j) const
{
	if (i < 0 || i >= N_poloidal || j < 0 || j >= N_radial)
		return 0.;
	switch (eirene_density_source_)
	{
	case EireneDensitySource::Electron:
		return ne[i][j];
	case EireneDensitySource::HIon:
		return n_H_1[i][j];
	case EireneDensitySource::DIon:
		return n_D_1[i][j];
	case EireneDensitySource::TIon:
		return n_T_1[i][j];
	default:
		return 0.;
	}
}

double ParCollCar::eireneDensityTri(int tri) const
{
	if (tri < 0 || tri >= num_trimesh_)
		return 0.;
	if (Grid4.if_in_plasmagrid(tri))
	{
		const int i = Grid4.b2_index(tri, 0);
		const int j = Grid4.b2_index(tri, 1);
		switch (eirene_density_source_)
		{
		case EireneDensitySource::Electron:
		case EireneDensitySource::HIon:
		case EireneDensitySource::DIon:
		case EireneDensitySource::TIon:
			return eireneDensity(i, j);
		default:
			break;
		}
	}
	switch (eirene_density_source_)
	{
	case EireneDensitySource::HNeutralTri:
		return n_H_0_Tri[tri];
	case EireneDensitySource::H2NeutralTri:
		return n_H2_0_Tri[tri];
	case EireneDensitySource::DNeutralTri:
		return n_D_0_Tri[tri];
	case EireneDensitySource::D2NeutralTri:
		return n_D2_0_Tri[tri];
	case EireneDensitySource::TNeutralTri:
		return n_T_0_Tri[tri];
	case EireneDensitySource::T2NeutralTri:
		return n_T2_0_Tri[tri];
	default:
		return 0.;
	}
}

double ParCollCar::eireneTemperatureForDensityTri(int tri) const
{
	if (tri < 0 || tri >= num_trimesh_)
		return 0.;
	switch (eirene_density_source_)
	{
	case EireneDensitySource::HNeutralTri:
		return T_H_0_Tri[tri];
	case EireneDensitySource::H2NeutralTri:
		return T_H2_0_Tri[tri];
	case EireneDensitySource::DNeutralTri:
		return T_D_0_Tri[tri];
	case EireneDensitySource::D2NeutralTri:
		return T_D2_0_Tri[tri];
	case EireneDensitySource::TNeutralTri:
		return T_T_0_Tri[tri];
	case EireneDensitySource::T2NeutralTri:
		return T_T2_0_Tri[tri];
	default:
		return 0.;
	}
}

double ParCollCar::eireneRate(int i, int j) const
{
	if (eirene_rate_ == nullptr)
		return 0.;
	const double density = eireneDensity(i, j);
	if (density <= 0.)
		return 0.;
	double arg1 = ne[i][j];
	double arg2 = Te[i][j];
	const double heavy_scale = densitySourceMassScale(eirene_density_source_);
	if (eirene_argument_mode_ == EireneArgumentMode::SameDensityTemperature)
	{
		arg1 = density;
		arg2 = Ti[i][j] * heavy_scale;
		if (eirene_rate_->fit() == 3)
			arg1 *= heavy_scale;
	}
	else if (eirene_density_source_ == EireneDensitySource::Electron)
	{
		arg2 *= EireneElectronTemperatureScale;
	}
	else
	{
		arg2 = Ti[i][j] * heavy_scale;
		if (eirene_rate_->fit() == 3)
			arg1 *= heavy_scale;
	}
	return EireneRate(density, arg1, arg2);
}

double ParCollCar::eireneRateTri(int tri) const
{
	if (eirene_rate_ == nullptr || tri < 0 || tri >= num_trimesh_)
		return 0.;
	const double density = eireneDensityTri(tri);
	if (density <= 0.)
		return 0.;
	double arg1 = density;
	const double heavy_scale = densitySourceMassScale(eirene_density_source_);
	double arg2 = eireneTemperatureForDensityTri(tri) * heavy_scale;
	if (Grid4.if_in_plasmagrid(tri) &&
		eirene_argument_mode_ == EireneArgumentMode::ElectronDensityTemperature)
	{
		const int i = Grid4.b2_index(tri, 0);
		const int j = Grid4.b2_index(tri, 1);
		arg1 = ne[i][j];
		if (eirene_density_source_ == EireneDensitySource::Electron)
			arg2 = Te[i][j] * EireneElectronTemperatureScale;
		else
			arg2 = Ti[i][j] * heavy_scale;
	}
	if (eirene_rate_->fit() == 3 && eirene_density_source_ != EireneDensitySource::Electron)
		arg1 *= heavy_scale;
	return EireneRate(density, arg1, arg2);
}

std::size_t ParCollCar::statGridIndex(int i, int j) const
{
	return static_cast<std::size_t>(i) * N_radial + j;
}

void ParCollCar::clearDeferredStats()
{
	defer_stats_ = false;
	deferred_stat_scale_ = 1.0;
	pendingNumN_.clear();
	pendingNumMu_.clear();
	pendingNumMu1_.clear();
	pendingNumMu2_.clear();
	pendingNumE_.clear();
	pendingNumEN_.clear();
	pendingTriNumN_.clear();
	pendingTriNumMu_.clear();
	pendingTriNumMu0_.clear();
	pendingTriNumMu1_.clear();
	pendingTriNumMu2_.clear();
	pendingTriNumE_.clear();
	pendingTriNumEN_.clear();
	pendingNumNTL_.clear();
	pendingTriNumNTL_.clear();
	pendingNumMuTL_.clear();
	pendingNumETL_.clear();
	pendingTriNumMuTL_.clear();
	pendingTriNumETL_.clear();
	pendingNumEeTL_.clear();
	pendingTriNumEeTL_.clear();
}

void ParCollCar::BeginDeferredStats(double scale)
{
	defer_stats_ = true;
	deferred_stat_scale_ = scale;
	const std::size_t gridCells = static_cast<std::size_t>(N_poloidal) * N_radial;
	pendingNumN_.assign(gridCells, 0.0);
	pendingNumMu_.assign(gridCells, 0.0);
	pendingNumMu1_.assign(gridCells, 0.0);
	pendingNumMu2_.assign(gridCells, 0.0);
	pendingNumE_.assign(gridCells, 0.0);
	pendingNumEN_.assign(gridCells, 0.0);
	pendingTriNumN_.assign(num_trimesh_, 0.0);
	pendingTriNumMu_.assign(num_trimesh_, 0.0);
	pendingTriNumMu0_.assign(num_trimesh_, 0.0);
	pendingTriNumMu1_.assign(num_trimesh_, 0.0);
	pendingTriNumMu2_.assign(num_trimesh_, 0.0);
	pendingTriNumE_.assign(num_trimesh_, 0.0);
	pendingTriNumEN_.assign(num_trimesh_, 0.0);
	pendingNumNTL_.assign(gridCells, 0.0);
	pendingTriNumNTL_.assign(num_trimesh_, 0.0);
	pendingNumMuTL_.assign(gridCells, 0.0);
	pendingNumETL_.assign(gridCells, 0.0);
	pendingTriNumMuTL_.assign(num_trimesh_, 0.0);
	pendingTriNumETL_.assign(num_trimesh_, 0.0);
	pendingNumEeTL_.assign(gridCells, 0.0);
	pendingTriNumEeTL_.assign(num_trimesh_, 0.0);
}

void ParCollCar::EndDeferredStats()
{
	if (!defer_stats_)
		return;
	for (int i = 0; i < N_poloidal; ++i)
		for (int j = 0; j < N_radial; ++j)
		{
			const std::size_t idx = statGridIndex(i, j);
			Num_n_[i][j] += pendingNumN_[idx] * deferred_stat_scale_;
			Num_mu_[i][j] += pendingNumMu_[idx] * deferred_stat_scale_;
			Num_mu1_[i][j] += pendingNumMu1_[idx] * deferred_stat_scale_;
			Num_mu2_[i][j] += pendingNumMu2_[idx] * deferred_stat_scale_;
			Num_E_[i][j] += pendingNumE_[idx] * deferred_stat_scale_;
			Num_E_n_[i][j] += pendingNumEN_[idx] * deferred_stat_scale_;
		}
	for (int i = 0; i < num_trimesh_; ++i)
	{
		Tri_Num_n_[i] += pendingTriNumN_[i] * deferred_stat_scale_;
		Tri_Num_mu_[i] += pendingTriNumMu_[i] * deferred_stat_scale_;
		Tri_Num_mu_0_[i] += pendingTriNumMu0_[i] * deferred_stat_scale_;
		Tri_Num_mu_1_[i] += pendingTriNumMu1_[i] * deferred_stat_scale_;
		Tri_Num_mu_2_[i] += pendingTriNumMu2_[i] * deferred_stat_scale_;
		Tri_Num_E_[i] += pendingTriNumE_[i] * deferred_stat_scale_;
		Tri_Num_E_n_[i] += pendingTriNumEN_[i] * deferred_stat_scale_;
	}
	for (std::size_t i = 0; i < pendingNumNTL_.size() && i < Num_n_TL_.size(); ++i)
		Num_n_TL_[i] += pendingNumNTL_[i] * deferred_stat_scale_;
	for (std::size_t i = 0; i < pendingTriNumNTL_.size() && i < Tri_Num_n_TL_.size(); ++i)
		Tri_Num_n_TL_[i] += pendingTriNumNTL_[i] * deferred_stat_scale_;
	for (std::size_t i = 0; i < pendingNumMuTL_.size() && i < Num_mu_TL_.size(); ++i)
	{
		Num_mu_TL_[i] += pendingNumMuTL_[i] * deferred_stat_scale_;
		Num_E_TL_[i] += pendingNumETL_[i] * deferred_stat_scale_;
	}
	for (std::size_t i = 0; i < pendingTriNumMuTL_.size() && i < Tri_Num_mu_TL_.size(); ++i)
	{
		Tri_Num_mu_TL_[i] += pendingTriNumMuTL_[i] * deferred_stat_scale_;
		Tri_Num_E_TL_[i] += pendingTriNumETL_[i] * deferred_stat_scale_;
	}
	for (std::size_t i = 0; i < pendingNumEeTL_.size() && i < Num_Ee_TL_.size(); ++i)
		Num_Ee_TL_[i] += pendingNumEeTL_[i] * deferred_stat_scale_;
	for (std::size_t i = 0; i < pendingTriNumEeTL_.size() && i < Tri_Num_Ee_TL_.size(); ++i)
		Tri_Num_Ee_TL_[i] += pendingTriNumEeTL_[i] * deferred_stat_scale_;
	clearDeferredStats();
}

void ParCollCar::Clear()
{
	clearDeferredStats();
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
		{
			Sn_[i][j] = 0.;
			Smu_[i][j] = 0.;
			SE_[i][j] = 0.;
			Pra_[i][j] = 0.;
			// std::cout << i << ", " << j << endl;
			Num_n_[i][j] = 0.;
			Num_mu_[i][j] = 0.;
			Num_E_[i][j] = 0.;
			Num_E_n_[i][j] = 0.;
		}
	}

	for (int i = 0; i < num_trimesh_; i++)
	{
		Tri_Sn_[i] = 0.;
		Tri_Smu_[i] = 0.;
		Tri_SE_[i] = 0.;
		Tri_Pra_[i] = 0.;
		// std::cout << i << ", " << j << endl;
		Tri_Num_n_[i] = 0.;
		Tri_Num_mu_[i] = 0.;
		Tri_Num_E_[i] = 0.;
		Tri_Num_E_n_[i] = 0.;
	}
	std::fill(Num_n_TL_.begin(), Num_n_TL_.end(), 0.);
	std::fill(Tri_Num_n_TL_.begin(), Tri_Num_n_TL_.end(), 0.);
	for (auto *v : {&Num_mu_TL_, &Num_E_TL_, &Tri_Num_mu_TL_, &Tri_Num_E_TL_, &Num_Ee_TL_, &Tri_Num_Ee_TL_})
		std::fill(v->begin(), v->end(), 0.);
}

void ParCollCar::Set_K(int i)
{
	K_ - i;
}

int ParCollCar::K()
{
	return K_;
}

void ParCollCar::Stat(int Charge, double *n[N_POLOIDAL_GRID][N_RADIAL_GRID], ADAS *PraADAS, const std::vector<std::vector<double>> &ni)
{
	for (int i = RealCellBeginI(); i < RealCellEndI(); i++)
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); j++)
		{
			Sn_[i][j] = Num_n_[i][j];
			if (Num_n_[i][j] >= 1e-8)
			{
				Smu_[i][j] = Num_mu_[i][j] / Volume[i][j];
				SE_[i][j] = Num_E_[i][j] / Volume[i][j];
				SE_n_[i][j] = Num_E_n_[i][j] / Volume[i][j];
			}
		}
	if (PraADAS == NULL)
		return;
	for (int i = 0; i < N_poloidal; i++)
		for (int j = 0; j < N_radial; j++)
		{
			if (e_or_i_ == 1)
				Pra_[i][j] = n[i][j][Charge] * ne[i][j] * PraADAS->cal(Te[i][j], ne[i][j], Charge);
			if (e_or_i_ == 2)
				Pra_[i][j] = n[i][j][Charge] * ni[i][j] * PraADAS->cal(Ti[i][j], ni[i][j], Charge);
		}
}

void ParCollCar::Stat_Tri(int Charge, const std::vector<std::vector<double>> &n, ADAS *PraADAS, const std::vector<std::vector<double>> &ni)
{
	for (int i = 0; i < num_trimesh_; i++)
	{
		Tri_Sn_[i] = Tri_Num_n_[i];
		if (Tri_Num_n_[i] >= 1e-8)
		{
			Tri_Smu_[i] = Tri_Num_mu_[i] / Grid4.triVolume(i);
			Tri_SE_[i] = Tri_Num_E_[i] / Grid4.triVolume(i);
			Tri_SE_n_[i] = Tri_Num_E_n_[i] / Grid4.triVolume(i);
		}
	}
	if (PraADAS == NULL)
		return;
	for (int i = 0; i < num_trimesh_; i++)
	{
		if (Grid4.if_in_plasmagrid(i))
		{
			if (e_or_i_ == 1)
				Tri_Pra_[i] = n[i][Charge] * ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)] * PraADAS->cal(Te[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], Charge);
			else if (e_or_i_ == 2)
				Tri_Pra_[i] = n[i][Charge] * ni[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)] * PraADAS->cal(Ti[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], ni[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], Charge);
		}
	}
}

void ParCollCar::Stat1(int Charge, double *n[N_POLOIDAL_GRID][N_RADIAL_GRID], ADAS *PraADAS, const std::vector<std::vector<double>> &ni)
{
	for (int i = RealCellBeginI(); i < RealCellEndI(); i++)
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); j++)
		{
			if (Num_n_[i][j] >= 1e-8)
			{
				Smu1_[i][j] = Num_mu1_[i][j] / Volume[i][j];
				Smu2_[i][j] = Num_mu2_[i][j] / Volume[i][j];
			}
		}
	if (PraADAS == NULL)
		return;
}

void ParCollCar::StatEIRENE(int Charge, double *n[N_POLOIDAL_GRID][N_RADIAL_GRID], EIRENE *PraEIRENE, double E, double **ni)
{
	for (int i = 0; i < N_poloidal; i++)
		for (int j = 0; j < N_radial; j++)
		{
			Sn_[i][j] = Num_n_[i][j];
			Smu_[i][j] = Num_mu_[i][j] / Volume[i][j];
			SE_[i][j] = Num_E_[i][j] / Volume[i][j];
			if (e_or_i_ == 1)
				Pra_[i][j] = n[i][j][Charge] * ne[i][j] * PraEIRENE->cal(ne[i][j], Te[i][j]) * qe - Num_n_[i][j] * E * 1.6e-19;
			if (e_or_i_ == 2)
				Pra_[i][j] = n[i][j][Charge] * ni[i][j] * PraEIRENE->cal(ni[i][j], Ti[i][j]) * qe;
		}
}

void ParCollCar::StatEIRENE_Tri(int Charge, std::vector<std::vector<double>> &n, EIRENE *PraEIRENE, double E, const std::vector<std::vector<double>> &ni)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		Tri_Sn_[i] = Tri_Num_n_[i];
		Tri_Smu_[i] = Tri_Num_mu_[i] / Grid4.triVolume(i);
		Tri_SE_[i] = Tri_Num_E_[i] / Grid4.triVolume(i);
		if (Grid4.if_in_plasmagrid(i))
		{
			if (e_or_i_ == 1)
				Tri_Pra_[i] = n[i][Charge] * ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)] * PraEIRENE->cal(ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], Te[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)]) * qe - Tri_Num_n_[i] * E * 1.6e-19;
			if (e_or_i_ == 2)
				Tri_Pra_[i] = n[i][Charge] * ni[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)] * PraEIRENE->cal(ni[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], Ti[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)]) * qe;
		}
	}
}

void ParCollCar::RecStat(int Charge, double *n[N_POLOIDAL_GRID][N_RADIAL_GRID], ADAS *PraADAS)
{
	for (int i = RealCellBeginI(); i < RealCellEndI(); i++)
		for (int j = RealCellBeginJ(); j < RealCellEndJ(); j++)
		{
			Sn_[i][j] = Num_n_[i][j];
			Smu_[i][j] = Num_mu_[i][j] / Volume[i][j];
			SE_[i][j] = Num_E_[i][j] / Volume[i][j];
			Pra_[i][j] = n[i][j][Charge] * ne[i][j] * PraADAS->cal(Te[i][j], ne[i][j], Charge - 1);
		}
}

void ParCollCar::RecStat_Tri(int Charge, const std::vector<std::vector<double>> &n, ADAS *PraADAS)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		if (Grid4.if_in_plasmagrid(i))
		{
			Tri_Sn_[i] = Tri_Num_n_[i];
			Tri_Smu_[i] = Tri_Num_mu_[i] / Grid4.triVolume(i);
			Tri_SE_[i] = Tri_Num_E_[i] / Grid4.triVolume(i);
			Tri_Pra_[i] = n[i][Charge] * ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)] * PraADAS->cal(Te[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], ne[Grid4.b2_index(i, 0)][Grid4.b2_index(i, 1)], Charge - 1);
		}
	}
}

void ParCollCar::OutSn(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << Sn_[i][j] << "\t";
		in << '\n';
	}
}

void ParCollCar::OutSn_Tri(std::ofstream &in)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		in << Tri_Sn_[i] << '\n';
	}
}

void ParCollCar::OutSmu(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << Smu_[i][j] << "\t";
		in << '\n';
	}
}

void ParCollCar::OutSmu_Tri(std::ofstream &in)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		in << Tri_Smu_[i] << '\n';
	}
}

void ParCollCar::OutSmu1(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << Smu1_[i][j] << "\t";
		in << '\n';
	}
}
void ParCollCar::OutSmu2(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << Smu2_[i][j] << "\t";
		in << '\n';
	}
}

void ParCollCar::OutSE(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << SE_[i][j] << "\t";
		in << '\n';
	}
}

void ParCollCar::OutSE_Tri(std::ofstream &in)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		in << Tri_SE_[i] << '\n';
	}
}

void ParCollCar::OutSE_n(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << SE_n_[i][j] << "\t";
		in << '\n';
	}
}

void ParCollCar::OutPra(std::ofstream &in)
{
	for (int i = 0; i < N_poloidal; i++)
	{
		for (int j = 0; j < N_radial; j++)
			in << Pra_[i][j] << " ";
		in << '\n';
	}
}

void ParCollCar::OutPra_Tri(std::ofstream &in)
{
	for (int i = 0; i < Grid4.num_tris(); i++)
	{
		in << Tri_Pra_[i] << '\n';
	}
}

double ParCollCar::Sn(int X, int Y)
{
	return Sn_[X][Y];
}

double ParCollCar::Sn(int XY)
{
	return Tri_Sn_[XY];
}

double ParCollCar::Smu(int X, int Y)
{
	return Smu_[X][Y];
}

double ParCollCar::Smu(int XY)
{
	return Tri_Smu_[XY];
}
double ParCollCar::SE(int X, int Y)
{
	return SE_[X][Y];
}

double ParCollCar::SE(int XY)
{
	return Tri_SE_[XY];
}
void ParCollCar::Setcs(int i, double cs)
{
	Tri_cs_[i] = cs;
}

void ParCollCar::Setcs(int i, int j, double cs)
{
	cs_[i][j] = cs;
}

void ParCollCar::n_Add(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumN_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_n_[XY[0]][XY[1]] += Var;
}

void ParCollCar::TL_Add(int tri, const int XY[], double weight_time)
{
	const double events = weight_time * cs_now_;
	if (!(events > 0.) || !std::isfinite(events))
		return;
	const bool cell_ok = XY[0] >= 0 && XY[0] < N_poloidal && XY[1] >= 0 && XY[1] < N_radial &&
		statGridIndex(XY[0], XY[1]) < Num_n_TL_.size();
	const bool tri_ok = tri >= 0 && static_cast<std::size_t>(tri) < Tri_Num_n_TL_.size();
	if (defer_stats_)
	{
		if (cell_ok)
			pendingNumNTL_[statGridIndex(XY[0], XY[1])] += events;
		if (tri_ok)
			pendingTriNumNTL_[tri] += events;
		return;
	}
	if (cell_ok)
		Num_n_TL_[statGridIndex(XY[0], XY[1])] += events;
	if (tri_ok)
		Tri_Num_n_TL_[tri] += events;
}

void ParCollCar::TL_AddMuE(int tri, const int XY[], double weight_time,
						   double mu_per_event, double energy_per_event, double electron_energy_per_event)
{
	TL_AddExpected(tri, XY, weight_time * cs_now_, mu_per_event, energy_per_event, electron_energy_per_event, false);
}

void ParCollCar::TL_AddExpected(int tri, const int XY[], double events, double mu_per_event,
								double energy_per_event, double electron_energy_per_event, bool count_events)
{
	if (!(events > 0.) || !std::isfinite(events) || !std::isfinite(mu_per_event) ||
		!std::isfinite(energy_per_event) || !std::isfinite(electron_energy_per_event))
		return;
	const bool cell_ok = XY[0] >= 0 && XY[0] < N_poloidal && XY[1] >= 0 && XY[1] < N_radial &&
		statGridIndex(XY[0], XY[1]) < Num_mu_TL_.size();
	const bool tri_ok = tri >= 0 && static_cast<std::size_t>(tri) < Tri_Num_mu_TL_.size();
	auto &cell_n = defer_stats_ ? pendingNumNTL_ : Num_n_TL_;
	auto &cell_mu = defer_stats_ ? pendingNumMuTL_ : Num_mu_TL_;
	auto &cell_e = defer_stats_ ? pendingNumETL_ : Num_E_TL_;
	auto &cell_ee = defer_stats_ ? pendingNumEeTL_ : Num_Ee_TL_;
	auto &tri_n = defer_stats_ ? pendingTriNumNTL_ : Tri_Num_n_TL_;
	auto &tri_mu = defer_stats_ ? pendingTriNumMuTL_ : Tri_Num_mu_TL_;
	auto &tri_e = defer_stats_ ? pendingTriNumETL_ : Tri_Num_E_TL_;
	auto &tri_ee = defer_stats_ ? pendingTriNumEeTL_ : Tri_Num_Ee_TL_;
	if (cell_ok)
	{
		const std::size_t k = statGridIndex(XY[0], XY[1]);
		if (count_events)
			cell_n[k] += events;
		cell_mu[k] += events * mu_per_event;
		cell_e[k] += events * energy_per_event;
		cell_ee[k] += events * electron_energy_per_event;
	}
	if (tri_ok)
	{
		if (count_events)
			tri_n[tri] += events;
		tri_mu[tri] += events * mu_per_event;
		tri_e[tri] += events * energy_per_event;
		tri_ee[tri] += events * electron_energy_per_event;
	}
}

double ParCollCar::Num_Ee_TL(int i, int j) const
{
	const std::size_t index = statGridIndex(i, j);
	return index < Num_Ee_TL_.size() ? Num_Ee_TL_[index] : 0.;
}

double ParCollCar::Num_mu_TL(int i, int j) const
{
	const std::size_t index = statGridIndex(i, j);
	return index < Num_mu_TL_.size() ? Num_mu_TL_[index] : 0.;
}

double ParCollCar::Num_E_TL(int i, int j) const
{
	const std::size_t index = statGridIndex(i, j);
	return index < Num_E_TL_.size() ? Num_E_TL_[index] : 0.;
}

double ParCollCar::Num_n_TL(int i, int j) const
{
	const std::size_t index = statGridIndex(i, j);
	return index < Num_n_TL_.size() ? Num_n_TL_[index] : 0.;
}

void ParCollCar::n_Add(int XY, double Var)
{
	if (defer_stats_)
	{
		pendingTriNumN_[XY] += Var;
		return;
	}
	Tri_Num_n_[XY] += Var;
}

void ParCollCar::Mu_Add(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumMu_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_mu_[XY[0]][XY[1]] += Var;
}

void ParCollCar::Mu_Add(int XY, double Var0, double Var1, double Var2)
{
	if (defer_stats_)
	{
		pendingTriNumMu0_[XY] += Var0;
		pendingTriNumMu1_[XY] += Var1;
		pendingTriNumMu2_[XY] += Var2;
		return;
	}
	Tri_Num_mu_0_[XY] += Var0;
	Tri_Num_mu_1_[XY] += Var1;
	Tri_Num_mu_2_[XY] += Var2;
}

void ParCollCar::Mu_Add(int XY, double Var)
{
	if (defer_stats_)
	{
		pendingTriNumMu_[XY] += Var;
		return;
	}
	Tri_Num_mu_[XY] += Var;
}

void ParCollCar::Mu_Add1(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumMu1_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_mu1_[XY[0]][XY[1]] += Var;
}

void ParCollCar::Mu_Add2(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumMu2_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_mu2_[XY[0]][XY[1]] += Var;
}

void ParCollCar::E_Add(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumE_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_E_[XY[0]][XY[1]] += Var;
}

void ParCollCar::E_Add(int XY, double Var)
{
	if (defer_stats_)
	{
		pendingTriNumE_[XY] += Var;
		return;
	}
	Tri_Num_E_[XY] += Var;
}

void ParCollCar::E_n_Add(int XY[], double Var)
{
	if (defer_stats_)
	{
		pendingNumEN_[statGridIndex(XY[0], XY[1])] += Var;
		return;
	}
	Num_E_n_[XY[0]][XY[1]] += Var;
}

void ParCollCar::E_n_Add(int XY, double Var)
{
	if (defer_stats_)
	{
		pendingTriNumEN_[XY] += Var;
		return;
	}
	Tri_Num_E_n_[XY] += Var;
}

void ParCollCar::SetPra(int i, int j, double Var)
{
	Pra_[i][j] = Var;
}

void ParCollCar::SetPra_Tri(int i, double Var)
{
	Tri_Pra_[i] = Var;
}

void ParCollCar::Pra_Add(int XY[], double Var)
{
	Pra_[XY[0]][XY[1]] += Var;
}

void ParCollCar::Pra_Add(int XY, double Var)
{
	Tri_Pra_[XY] += Var;
}

int ZonefromXY(int X, int Y)
{
	return zoneFromB2Index(X, Y);
}

int Particle::IfParticleOut(int i)
{
	double X1, Y1;
	if (i == 1 || i == 2 || i == 3)
	{
		X1 = Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i - 1, 0) - Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i, 0);
		Y1 = Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i - 1, 1) - Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i, 1);
	}
	else if (i == 4)
	{
		X1 = Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i - 1, 0) - Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 0);
		Y1 = Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(i - 1, 1) - Grid1.Plasma_Grid(XY_[0], XY_[1]).Grid_Point(0, 1);
	}
	if (V_[0] * Y1 - V_[1] * X1 > 0)
		return 0;
	else
		return 1;
}

double Xrecycling(double rand_, int a, int b)
{
	if (a < N_radial)
	{
		if (b == 0)
			return (Grid[1][a][3] - Grid[1][a][0]) * rand_ + Grid[1][a][0];
		else
			return (Grid[1][a][7] - Grid[1][a][4]) * rand_ + Grid[1][a][4];
	}
	else
	{
		if (b == 0)
			return (Grid[poloidalLastIndex()][a - N_radial][1] * Grid[poloidalLastIndex()][a - N_radial][2]) * rand_ + Grid[poloidalLastIndex()][a - N_radial][2];
		else
			return (Grid[poloidalLastIndex()][a - N_radial][5] * Grid[poloidalLastIndex()][a - N_radial][6]) * rand_ + Grid[poloidalLastIndex()][a - N_radial][6];
	}
}

/*void LXCatRead(double *Te_DATA, double *Cross_DATA, int Num_Array)
{
	ifstream input_temp;
	input_temp.open("path of file");
	for (int i = 0; i < Num_Array; i++)
	{
		input_temp >> Te_DATA[i] >> Cross_DATA[i];
	}
}

BoutReal interpolation_1D(BoutReal Te, double *Te_DATA, double *Cross_DATA, int Num_Array)
{
	int Num_Key;
	if (Te < Te_DATA[0])
	{
		std::cerr << "Te for this collison is too low" << endl;
		return Cross_DATA[0];
	}
	else if (Te > Cross_DATA[Num_Array])
	{
		std::cerr << "Te for this collison is too large" << endl;
		return Cross_DATA[Num_Array];
	}
	else
		Num_Key = BinarySearch(Te_DATA, 0, Num_Array, Te);
	return (Te * (Cross_DATA[Num_Key + 1] - Cross_DATA[Num_Key]) + Te_DATA[Num_Key] * Cross_DATA[Num_Key] - Te_DATA[Num_Key] * Cross_DATA[Num_Key + 1]) / (Te_DATA[Num_Key + 1] - Te_DATA[Num_Key]);
}*/
FluxTracker::FluxTracker() {}

FluxTracker::FluxTracker(int nRegion, int nBin, double eMin, double eMax,
						 bool trackMom, bool trackPow)
	: NREG_(nRegion), NBIN_(nBin), E_MIN_(eMin), E_MAX_(eMax),
	  trackMom_(trackMom), trackPow_(trackPow),
	  flux_(static_cast<std::size_t>(nRegion) * nRegion, 0.0),
	  hist_(static_cast<std::size_t>(nRegion) * nRegion * nBin, 0.0)
{
	if (trackMom_)
		momFlux_.assign(static_cast<std::size_t>(NREG_) * NREG_, {0.0, 0.0, 0.0});
	if (trackPow_)
		powFlux_.assign(static_cast<std::size_t>(NREG_) * NREG_, 0.0);
}

std::size_t FluxTracker::regionIndex(int from, int to) const
{
	return static_cast<std::size_t>(from) * NREG_ + to;
}

std::size_t FluxTracker::histIndex(int from, int to, int bin) const
{
	return regionIndex(from, to) * NBIN_ + bin;
}

std::size_t FluxTracker::gridIndex(int i, int j) const
{
	return static_cast<std::size_t>(i) * NY_ + j;
}

std::size_t FluxTracker::gridHistIndex(int i, int j, int bin) const
{
	return gridIndex(i, j) * NBIN_ + bin;
}

bool FluxTracker::FluxTraInit(int nRegion, int nBin,
							  double eMin, double eMax,
							  int nx, int ny,
							  bool trackMom, bool trackPow)
{
	if (inited_)
		return false;

	NREG_ = nRegion;
	NBIN_ = nBin;
	E_MIN_ = eMin;
	E_MAX_ = eMax;
	trackMom_ = trackMom;
	trackPow_ = trackPow;
	NX_ = nx;
	NY_ = ny;
	gridEnabled_ = true;

	const std::size_t regionCells = static_cast<std::size_t>(NREG_) * NREG_;
	const std::size_t gridCells = static_cast<std::size_t>(NX_) * NY_;
	flux_.assign(regionCells, 0.0);
	hist_.assign(regionCells * NBIN_, 0.0);
	gridHist_.assign(gridCells * NBIN_, 0.0);

	if (trackMom_)
	{
		momFlux_.assign(regionCells, {0.0, 0.0, 0.0});
		gridMom_.assign(gridCells, {0.0, 0.0, 0.0});
	}
	if (trackPow_)
	{
		powFlux_.assign(regionCells, 0.0);
		gridPow_.assign(gridCells, 0.0);
	}

	inited_ = true;
	return true;
}

void FluxTracker::accumulate(int from, int to, double E,
							 double vx, double vy, double vz, double w)
{
	assert(from >= 0 && from < NREG_ && to >= 0 && to < NREG_);
	const std::size_t region = regionIndex(from, to);
	flux_[region] += w;

	int bin = int((E - E_MIN_) / (E_MAX_ - E_MIN_) * NBIN_);
	if (bin < 0)
		bin = 0;
	else if (bin >= NBIN_)
		bin = NBIN_ - 1;
	hist_[histIndex(from, to, bin)] += w;

	if (trackMom_)
	{
		momFlux_[region][0] += w * vx;
		momFlux_[region][1] += w * vy;
		momFlux_[region][2] += w * vz;
	}
	if (trackPow_)
		powFlux_[region] += w * E;
}

void FluxTracker::write_H5(const std::string &fn, const std::string &grp) const
{
	try
	{
		H5File file(fn, H5F_ACC_TRUNC);
		Group g = file.createGroup("MyGroup");

		hsize_t d2[2]{(hsize_t)NREG_, (hsize_t)NREG_};
		DataSpace s2(2, d2);
		DataSet dsFlux = g.createDataSet("flux", PredType::NATIVE_DOUBLE, s2);
		dsFlux.write(flux_.data(), PredType::NATIVE_DOUBLE);

		hsize_t d3[3]{(hsize_t)NREG_, (hsize_t)NREG_, (hsize_t)NBIN_};
		DataSpace s3(3, d3);
		DataSet dsHist = g.createDataSet("hist", PredType::NATIVE_DOUBLE, s3);
		dsHist.write(hist_.data(), PredType::NATIVE_DOUBLE);

		if (trackMom_)
		{
			hsize_t dimsMom[3]{(hsize_t)NREG_, (hsize_t)NREG_, 3};
			DataSpace spaceMom(3, dimsMom);
			DataSet dsMom = g.createDataSet("momFlux", PredType::NATIVE_DOUBLE, spaceMom);
			dsMom.write(momFlux_.data(), PredType::NATIVE_DOUBLE);
		}
		if (trackPow_)
		{
			DataSet dsPow = g.createDataSet("powFlux", PredType::NATIVE_DOUBLE, s2);
			dsPow.write(powFlux_.data(), PredType::NATIVE_DOUBLE);
		}

		g.createAttribute("E_min", PredType::NATIVE_DOUBLE, DataSpace())
			.write(PredType::NATIVE_DOUBLE, &E_MIN_);
		g.createAttribute("E_max", PredType::NATIVE_DOUBLE, DataSpace())
			.write(PredType::NATIVE_DOUBLE, &E_MAX_);

		if (gridEnabled_)
		{
			hsize_t dims3[3]{(hsize_t)NX_, (hsize_t)NY_, (hsize_t)NBIN_};
			DataSpace space3(3, dims3);
			DataSet dsGridHist = g.createDataSet("gridHist", PredType::NATIVE_DOUBLE, space3);
			dsGridHist.write(gridHist_.data(), PredType::NATIVE_DOUBLE);

			if (trackMom_)
			{
				hsize_t dimsGridMom[3]{(hsize_t)NX_, (hsize_t)NY_, 3};
				DataSpace spaceGridMom(3, dimsGridMom);
				DataSet dsGridMom = g.createDataSet("gridMom", PredType::NATIVE_DOUBLE, spaceGridMom);
				dsGridMom.write(gridMom_.data(), PredType::NATIVE_DOUBLE);
			}
			if (trackPow_)
			{
				hsize_t dimsPow[2]{(hsize_t)NX_, (hsize_t)NY_};
				DataSpace spacePow(2, dimsPow);
				DataSet dsGridPow = g.createDataSet("gridPow", PredType::NATIVE_DOUBLE, spacePow);
				dsGridPow.write(gridPow_.data(), PredType::NATIVE_DOUBLE);
			}
		}

		std::cout << ">>> data saved to HDF5 file: " << fn << std::endl;
	}
	catch (const H5::Exception &ee)
	{
		std::cerr << "HDF5 write failed" << std::endl;
		ee.printErrorStack();
	}
}

void FluxTracker::accumulateGrid(int i, int j, double E,
								 double vx, double vy, double vz, double w)
{
	if (!gridEnabled_ || i < 0 || i >= NX_ || j < 0 || j >= NY_)
		return;

	int bin = int((E - E_MIN_) / (E_MAX_ - E_MIN_) * NBIN_);
	if (bin < 0)
		bin = 0;
	else if (bin >= NBIN_)
		bin = NBIN_ - 1;

	const std::size_t grid = gridIndex(i, j);
	gridHist_[gridHistIndex(i, j, bin)] += w;
	if (trackMom_)
	{
		gridMom_[grid][0] += w * vx;
		gridMom_[grid][1] += w * vy;
		gridMom_[grid][2] += w * vz;
	}
	if (trackPow_)
		gridPow_[grid] += w * E;
}

void FluxTracker::normalizeByVolume()
{
	assert(gridEnabled_);
	for (int i = 0; i < NX_; ++i)
	{
		for (int j = 0; j < NY_; ++j)
		{
			const double V = Volume[i][j];
			if (V <= 0.0)
				continue;

			const std::size_t grid = gridIndex(i, j);
			for (int b = 0; b < NBIN_; ++b)
				gridHist_[gridHistIndex(i, j, b)] /= V;
			if (trackMom_)
			{
				gridMom_[grid][0] /= V;
				gridMom_[grid][1] /= V;
				gridMom_[grid][2] /= V;
			}
			if (trackPow_)
				gridPow_[grid] /= V;
		}
	}
}

/// @brief Set and calculate the relative velocity
/// @param Vi0 V_x of ion
/// @param Vi1 V_y of ion
/// @param Vi2 V_z of ion
/// @param Vn0 V_x of neutral particle
/// @param Vn1 V_y of neutral particle
/// @param Vn2 V_z of neutral particle
void ParCollCar::Set_V_relative(double Vi0, double Vi1, double Vi2, double Vn0, double Vn1, double Vn2)
{
	V_relative_[0] = Vi0 - Vn0;
	V_relative_[1] = Vi1 - Vn1;
	V_relative_[2] = Vi2 - Vn2;
	V_relative_2_ = V_relative_[0] * V_relative_[0] + V_relative_[1] * V_relative_[1] + V_relative_[2] * V_relative_[2];
	V_2_relative_ = Tools::sqr(Vi0) + Tools::sqr(Vi1) + Tools::sqr(Vi2) - (Tools::sqr(Vn0) + Tools::sqr(Vn1) + Tools::sqr(Vn2));
}

/// @brief Difference of speed between ion and neutral particle
double ParCollCar::V_relative(int i)
{
	return V_relative_[i];
}

/// @brief Square of speed difference
double ParCollCar::V_relative_2()
{
	return V_relative_2_;
}

/// @brief Difference of the square of speed
double ParCollCar::V_2_relative()
{
	return V_2_relative_;
}

Vector3 calculate_dissociation_velocity(Vector3 v_mol, double E_diss, double m_h)
{
	// 物理常数
	const double eV_to_Joule = 1.60218e-19;

	// 1. 计算质心系下的各向同性速度 u
	// 能量守恒: E_diss = 0.5 * m * u^2 + 0.5 * m * u^2 = m * u^2
	double u_mag = std::sqrt((E_diss * eV_to_Joule) / m_h);

	// 2. 蒙特卡洛采样随机方向 (球坐标)
	double xi1 = Tools::Random(); // 随机数 0-1
	double xi2 = Tools::Random(); // 随机数 0-1

	double phi = 2.0 * M_PI * xi1;
	double cos_theta = 2.0 * xi2 - 1.0;
	double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);

	// 3. 构建局部坐标系 (Basis)
	// 我们需要一个基底 (n, e1, e2)，其中 n 平行于 v_mol
	Vector3 n = v_mol.normalize();

	// 处理分子静止的边缘情况
	if (v_mol.norm() == 0)
	{
		n = Vector3(0, 0, 1);
	}

	// 寻找垂直向量 e1
	// 技巧：找一个不与 n 平行的任意轴 aux，做叉乘
	Vector3 aux;
	if (std::abs(n.z) < 0.9)
	{
		aux = Vector3(0, 0, 1);
	}
	else
	{
		aux = Vector3(0, 1, 0);
	}

	Vector3 e1 = n.cross(aux).normalize();
	Vector3 e2 = n.cross(e1).normalize();

	// 4. 合成速度增量向量 vec_u
	// u_perp (垂直分量) = u * sin_theta * (cos_phi * e1 + sin_phi * e2)
	// u_para (平行分量) = u * cos_theta * n

	Vector3 u_vec = n * (u_mag * cos_theta) +
					e1 * (u_mag * sin_theta * std::cos(phi)) +
					e2 * (u_mag * sin_theta * std::sin(phi));

	// 5. 返回实验室系速度
	return v_mol + u_vec;
}

/// @brief Set and calculate the relative velocity
/// @param k 1 for boundrary of plasma; 2 for wall; 3 for target; 4 for Core; 5 for track betwween two other regions
/// @param oritation 1 for out; 2 for in
void Particle::NeutralFluxStatistics(int k, int oritation)
{
	// The region-transfer table is defined by classical EAST poloidal indices.
	if (K_BenchmarkCore || WideGridMode)
		return;
	if (k == 1)
	{
		if (oritation == 1)
		{
			if (XY_[0] < 12)
				FT_.accumulate(0, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 24)
				FT_.accumulate(1, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 32)
				FT_.accumulate(2, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 48)
				FT_.accumulate(3, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 64)
				FT_.accumulate(4, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 72)
				FT_.accumulate(5, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 84)
				FT_.accumulate(6, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else
				FT_.accumulate(7, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
		if (oritation == 2)
		{
			if (XY_[0] < 12)
				FT_.accumulate(9, 0, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 24)
				FT_.accumulate(9, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 32)
				FT_.accumulate(9, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 48)
				FT_.accumulate(9, 3, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 64)
				FT_.accumulate(9, 4, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 72)
				FT_.accumulate(9, 5, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] < 84)
				FT_.accumulate(9, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else
				FT_.accumulate(9, 7, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
	}
	else if (k == 2)
	{
		if (oritation == 1)
			FT_.accumulate(9, 10, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		if (oritation == 2)
			FT_.accumulate(10, 9, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
	}
	else if (k == 3)
	{
		if (oritation == 1)
		{
			if (XY_[0] == 1)
				FT_.accumulate(0, 10, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] == poloidalLastIndex())
				FT_.accumulate(7, 10, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
		if (oritation == 2)
		{
			if (XY_[0] == 1)
				FT_.accumulate(10, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			else if (XY_[0] == poloidalLastIndex())
				FT_.accumulate(10, 7, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
	}
	else if (k == 4)
	{
		if (XY_[0] < 12)
			FT_.accumulate(0, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		else if (XY_[0] < 25)
			FT_.accumulate(1, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		if (XY_[0] > 84)
			FT_.accumulate(7, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		else if (XY_[0] > 75)
			FT_.accumulate(6, 8, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
	}
	else if (k == 5)
	{
		if (XY_[0] == 72 && Tri_B2_[Tri_Index_][0] == 25)
		{
			FT_.accumulate(5, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
		else if (XY_[0] == 24 && Tri_B2_[Tri_Index_][0] == 73)
		{
			FT_.accumulate(1, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
		else
		{
			if (XY_[0] == 12 && Tri_B2_[Tri_Index_][0] == 13)
				FT_.accumulate(0, 1, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 24 && Tri_B2_[Tri_Index_][0] == 25)
				FT_.accumulate(1, 2, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 32 && Tri_B2_[Tri_Index_][0] == 33)
				FT_.accumulate(2, 3, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 48 && Tri_B2_[Tri_Index_][0] == 49)
				FT_.accumulate(3, 4, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 64 && Tri_B2_[Tri_Index_][0] == 65)
				FT_.accumulate(4, 5, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 72 && Tri_B2_[Tri_Index_][0] == 73)
				FT_.accumulate(5, 6, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
			if (XY_[0] == 84 && Tri_B2_[Tri_Index_][0] == 85)
				FT_.accumulate(6, 7, Tn_, V_[0], V_[1], V_[2], Weight_ * NumPar_now);
		}
	}
}

string fatename(int i)
{
	string Fate;
	if (i == -1)
		Fate = "All";
	else if (i == 1)
		Fate = "CX";
	else if (i == 2)
		Fate = "recycling";
	else if (i == 3)
		Fate = "puff";
	else if (i == 4)
		Fate = "rec";
	else if (i == 5)
		Fate = "ion";
	else if (i == 6)
		Fate = "mar";
	else if (i == 7)
		Fate = "Diss";
	else if (i == 8)
		Fate = "Diss2";
	else if (i == 9)
		Fate = "elastic";
	else if (i == 10)
		Fate = "DS0";
	else if (i == 11)
		Fate = "DS1";
	else if (i == 12)
		Fate = "DS2";
	else if (i == 13)
		Fate = "DS3";
	else if (i == 14)
		Fate = "Diss1";
	else if (i == 15)
		Fate = "reflect";
	else if (i == 16)
		Fate = "thermalrelease";
	return Fate;
}

string sourcename(int i)
{
	string Source;
	if (i == 0)
		Source = "no";
	else if (i == 1)
		Source = "target";
	else if (i == 2)
		Source = "puffport";
	else if (i == 3)
		Source = "D";
	else if (i == 4)
		Source = "D2";
	else if (i == 5)
		Source = "CD4";
	else if (i == 6)
		Source = "CD3";
	else if (i == 7)
		Source = "CD2";
	else if (i == 8)
		Source = "CD1";
	else if (i == 9)
		Source = "C";
	else if (i == 10)
		Source = "Ar";
	else if (i == 11)
		Source = "wall";
	else if (i == 12)
		Source = "SOL";
	else if (i == 13)
		Source = "H";
	else if (i == 14)
		Source = "H2";
	else if (i == 15)
		Source = "T";
	else if (i == 16)
		Source = "T2";
	else if (i == 17)
		Source = "e";
	else if (i == 18)
		Source = "Core";
	else if (i == 19)
		Source = "PlasmaBoundry";
	else if (i == 20)
		Source = "target_1";
	else
		Source = "not set";
	return Source;
}
