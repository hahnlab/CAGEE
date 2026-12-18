#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

#include <Eigen/Dense>

#include "doctest.h"
#include "clade.h"
#include "post_order_transversal.h"

using namespace std;
using namespace Eigen;

namespace {

    bool separates_pair(const set<string>& descendants, const string& sp1, const string& sp2) 
    {
        const bool first_inside = descendants.count(sp1) != 0;
        const bool second_inside = descendants.count(sp2) != 0;
        return first_inside != second_inside;
    }

    VectorXd solve_nonnegative_least_squares(const MatrixXd& A, const VectorXd& b)
    {
        if (A.cols() == 0)
            return VectorXd();

        VectorXd x = VectorXd::Zero(A.cols());
        VectorXd residual = b; // b - A*x, and x starts at zero

        constexpr int max_iterations = 10000;
        constexpr double tolerance = 1e-12;

        VectorXd column_norm_squared(A.cols());
        for (Index j = 0; j < A.cols(); ++j)
            column_norm_squared[j] = A.col(j).squaredNorm();

        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            double max_change = 0.0;

            for (Index j = 0; j < A.cols(); ++j) {
                const double norm2 = column_norm_squared[j];
                if (norm2 == 0.0)
                    continue;

                const double old_value = x[j];
                const double candidate = old_value + A.col(j).dot(residual) / norm2;
                const double new_value = std::max(0.0, candidate);
                const double delta = new_value - old_value;

                if (delta != 0.0) {
                    x[j] = new_value;
                    residual.noalias() -= A.col(j) * delta;
                    max_change = std::max(max_change, std::abs(delta));
                }
            }

            if (max_change < tolerance)
                break;
        }
        return x;
    }
} // namespace

post_order_transversal::post_order_transversal(distance_matrix distances, vector<string> species_names,
    const clade* tree): _distances(std::move(distances)), _species_names(std::move(species_names)), _tree(tree)
{
    if (_tree == nullptr)
        throw runtime_error("Cannot fit branch weights to a null tree.");
}

double post_order_transversal::distance(const string& sp1, const string& sp2) const
{
    if (sp1 == sp2) { return 0.0; }

    auto it = _distances.find(make_pair(sp1, sp2));
    if (it != _distances.end())
        return it->second;

    it = _distances.find(make_pair(sp2, sp1));
    if (it != _distances.end())
        return it->second;

    throw runtime_error("Missing pairwise distance for " + sp1 + " and " + sp2 + ".");
}

map<const clade*, set<string>> post_order_transversal::build_descendant_tip_sets() const
{
    map<const clade*, set<string>> descendant_tips;

    // clade::reverse_level_* is already a child-before-parent traversal.
    // Therefore every child's tip set has been computed before its parent.
    for (auto it = _tree->reverse_level_begin(); it != _tree->reverse_level_end(); ++it) {
        const clade* node = *it;
        set<string> tips;

        if (node->is_leaf()) {
            tips.insert(node->get_taxon_name());
        }
        else {
            for (auto child = node->descendant_begin(); child != node->descendant_end(); ++child) {
                const auto& child_tips = descendant_tips.at(*child);
                tips.insert(child_tips.begin(), child_tips.end());
            }
        }

        descendant_tips[node] = std::move(tips);
    }

    return descendant_tips;
}

post_order_transversal::branch_weight_map
post_order_transversal::fit_branch_weights() const
{
    const auto descendant_tips = build_descendant_tip_sets();
    const set<string>& tree_tips = descendant_tips.at(_tree);

    for (const auto& species : _species_names) {
        if (tree_tips.count(species) == 0)
            throw runtime_error("Species " + species + " is present in the distance matrix but not in the user tree.");
    }

    // Pairwise distances cannot separately identify the two edges incident
    // to a degree-2 root: only their sum is identifiable. Fit one synthetic
    // root-crossing edge and split its fitted length equally afterward.
    vector<const clade*> root_children;
    for (auto it = _tree->descendant_begin(); it != _tree->descendant_end(); ++it)
        root_children.push_back(*it);

    const bool binary_root = root_children.size() == 2;

    vector<const clade*> fitted_branches;
    for (auto it = _tree->reverse_level_begin(); it != _tree->reverse_level_end(); ++it) {
        const clade* node = *it;
        if (node->is_root())
            continue;

        if (binary_root &&
            (node == root_children[0] || node == root_children[1]))
            continue;

        fitted_branches.push_back(node);
    }

    const size_t number_of_pairs =
        (_species_names.size() * (_species_names.size() - 1)) / 2;
    const size_t number_of_columns = fitted_branches.size() + (binary_root ? 1 : 0);

    if (number_of_pairs == 0 || number_of_columns == 0)
        throw runtime_error("Not enough species/branches to fit pairwise distances.");

    MatrixXd A(number_of_pairs, number_of_columns);
    VectorXd b(number_of_pairs);

    size_t row = 0;
    for (size_t i = 0; i < _species_names.size(); ++i) {
        for (size_t j = i + 1; j < _species_names.size(); ++j) {
            const string& sp1 = _species_names[i];
            const string& sp2 = _species_names[j];
            const double observed_distance = distance(sp1, sp2);

            if (!std::isfinite(observed_distance) || observed_distance < 0.0)
                throw runtime_error("Pairwise distances must be finite and non-negative.");

            // Fitch-Margoliash-style weighting (power P=2):
            // minimize sum((observed - fitted)^2 / observed^2).
            // Multiplying the row by 1 / observed gives an ordinary LS system.
            const double safe_distance = std::max(observed_distance, 1e-12);
            const double sqrt_weight = 1.0 / safe_distance;

            size_t column = 0;
            for (const clade* branch : fitted_branches) {
                A(row, column++) = separates_pair(descendant_tips.at(branch), sp1, sp2)
                    ? sqrt_weight
                    : 0.0;
            }

            if (binary_root) {
                const bool crosses_root =
                    separates_pair(descendant_tips.at(root_children[0]), sp1, sp2);
                A(row, column) = crosses_root ? sqrt_weight : 0.0;
            }

            b[row] = observed_distance * sqrt_weight;
            ++row;
        }
    }

    const VectorXd fitted = solve_nonnegative_least_squares(A, b);

    branch_weight_map result;
    size_t column = 0;
    for (const clade* branch : fitted_branches)
        result[branch] = fitted[column++];

    if (binary_root) {
        const double root_path_length = fitted[column];
        result[root_children[0]] = root_path_length / 2.0;
        result[root_children[1]] = root_path_length / 2.0;
    }

    // For a non-binary root, its child edges were fitted normally above.
    return result;
}

TEST_CASE("post_order_transversal fits a fixed non-ultrametric topology")
{
    unique_ptr<clade> tree(parse_newick("(A:1,B:1,C:1);"));

    post_order_transversal::distance_matrix distances;
    distances[make_pair("A", "B")] = 3.0; // 1 + 2
    distances[make_pair("A", "C")] = 4.0; // 1 + 3
    distances[make_pair("B", "C")] = 5.0; // 2 + 3

    post_order_transversal fitter(distances, {"A", "B", "C"}, tree.get());
    auto weights = fitter.fit_branch_weights();

    CHECK(weights.at(tree->find_descendant("A")) == doctest::Approx(1.0));
    CHECK(weights.at(tree->find_descendant("B")) == doctest::Approx(2.0));
    CHECK(weights.at(tree->find_descendant("C")) == doctest::Approx(3.0));
}

TEST_CASE("post_order_transversal handles an unidentifiable binary root deterministically")
{
    unique_ptr<clade> tree(parse_newick("(A:1,B:1);"));

    post_order_transversal::distance_matrix distances;
    distances[make_pair("A", "B")] = 2.0;

    post_order_transversal fitter(distances, {"A", "B"}, tree.get());
    auto weights = fitter.fit_branch_weights();

    // Only the sum of the two root-adjacent branches is identified by
    // tip-to-tip distances; the fitter splits that sum equally.
    CHECK(weights.at(tree->find_descendant("A")) == doctest::Approx(1.0));
    CHECK(weights.at(tree->find_descendant("B")) == doctest::Approx(1.0));
}
