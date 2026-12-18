#ifndef POST_ORDER_TRANSVERSAL_H
#define POST_ORDER_TRANSVERSAL_H

#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

class clade;

/// @brief Fits pairwise species distances directly onto a fixed user-supplied tree topology.
///
/// The topology is never changed or reconstructed. Each non-root clade represents
/// its incoming branch. A child-before-parent (postorder) traversal is used to
/// determine the descendant-tip set associated with each branch, and pairwise
/// tip distances are fitted to those branches using non-negative weighted least
/// squares.
class post_order_transversal {
public:
    using distance_matrix = std::map<std::pair<std::string, std::string>, double>;
    using branch_weight_map = std::map<const clade*, double>;

    /// @param distances Pairwise species distances, typically 1 - Spearman correlation.
    /// @param species_names Species represented in the distance matrix.
    /// @param tree Fixed user-supplied tree topology onto which branch weights are fitted.
    post_order_transversal(distance_matrix distances,
                           std::vector<std::string> species_names,
                           const clade* tree);

    /// @brief Fit one non-negative weight to each non-root branch of the user tree.
    /// @return Map keyed directly by clade pointers from the supplied user tree.
    branch_weight_map fit_branch_weights() const;

private:
    distance_matrix _distances;
    std::vector<std::string> _species_names;
    const clade* _tree;

    /// @brief Return the pairwise distance between two species, accepting either
    /// ordering of the species pair in the stored distance matrix.
    double distance(const std::string& sp1, const std::string& sp2) const;

    /// @brief Build the set of descendant tip names for every node in the tree
    /// using child-before-parent traversal.
    std::map<const clade*, std::set<std::string>> build_descendant_tip_sets() const;
};

#endif // POST_ORDER_TRANSVERSAL_H
