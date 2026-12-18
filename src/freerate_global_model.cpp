#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <numeric>
#include <iomanip>
#include <random>
#include <tuple>

#include <boost/math/tools/minima.hpp>

#include "doctest.h"
#include "easylogging++.h"

#include "freerate_global_model.h"
#include "user_data.h"
#include "inference_pruner.h"
#include "matrix_cache.h"
#include "prior.h"
#include "sigma.h"
#include "optimizer_scorer.h"   // for definition of compute_distribution_mean
#include "spearman.h"
#include "post_order_transversal.h"

using namespace std;
using namespace Eigen;

extern std::mt19937 randomizer_engine; // seeding random number engine
typedef vector<optional_probabilities> ASV;

const clade * get_sibling(const clade *c)
{
    if (c->is_root())
        return nullptr;
    auto p = c->get_parent();
    auto sib = find_if(p->descendant_begin(), p->descendant_end(), [&](clade *d) {
        return d != c;
    });
    return sib == p->descendant_end() ? nullptr : *sib;
}

double get_log_likelihood(const ASV& partial_likelihoods, const std::vector<double>& priors)
{
    std::vector<double> all_transcripts_likelihood(partial_likelihoods.size());

    transform(partial_likelihoods.begin(), partial_likelihoods.end(), all_transcripts_likelihood.begin(), [&](const optional_probabilities& a) {
        vector<double> t(a.probabilities().size());
        copy(a.probabilities().begin(), a.probabilities().end(), t.begin());
        return log(compute_prior_likelihood(t, priors));
    });

    double result = std::accumulate(all_transcripts_likelihood.begin(), all_transcripts_likelihood.end(), 0.0);
    if (std::isinf(result))
        result = 10000;
    return result;
}

void init_tips(const user_data &ud, transcript_clade_map<optional_probabilities> &probs, const matrix_cache &cache)
{
    for_each(ud.p_tree->reverse_level_begin(), ud.p_tree->reverse_level_end(), [&](const clade *p)
    {
        if (p->is_leaf())
        {
            for (auto& transcript : ud.gene_transcripts)
            {
                probs.get(&transcript, p).reserve(cache.create_vector());
                probs.get(&transcript, p).initialize(transcript.get_expression_value(p->get_taxon_name()), ud.bounds);
            }
        } 
    });
}


freerate_global_model::freerate_global_model(bool values_are_ratios, optimizer_parameters params) :
    model(nullptr, nullptr, nullptr), _values_are_ratios(values_are_ratios), _optimizer_params(params)
{
}

// This has a lot of elements in common with compute_node_probability. Can they be refactored?
double compute_node_likelihood(const clade* d,
                    transcript_clade_map<optional_probabilities>& probs, clademap<std::pair<double, double>>& sigmas,
                    const vector<double>& priors_by_bin, double sigsqd, matrix_cache& cache, const user_data& ud)
{
    auto p = d->get_parent();
    auto sib = get_sibling(d);
    cache.precalculate_matrices({ sigsqd, sigmas[sib].first }, { d->get_branch_length(), sib->get_branch_length() }, ud.bounds);

    for (auto& transcript : ud.gene_transcripts)
    {
        probs.get(&transcript, p).reserve(cache.create_vector());
    }

#pragma omp parallel for
    for (int i = 0; i < (int)ud.gene_transcripts.size(); ++i)
    {
        auto& transcript = ud.gene_transcripts[i];
        auto& node_probs = probs.get(&transcript, d);
        auto& parent_probs = probs.get(&transcript, p);
        auto& sib_probs = probs.get(&transcript, sib);
        if (node_probs.hasValue() || sib_probs.hasValue())
        {
            parent_probs.setOne();
        }

        if (node_probs.hasValue())
        {
            const MatrixXd& m = cache.get_matrix(d->get_branch_length(), sigsqd);
            VectorXd result = m * node_probs.probabilities();
            parent_probs.multiply_elements(result);
        }
        if (sib_probs.hasValue())
        {
            const MatrixXd& m = cache.get_matrix(sib->get_branch_length(), sigmas[sib].first);
            VectorXd result = m * sib_probs.probabilities();
            parent_probs.multiply_elements(result);
        }
    }

    auto lnl = get_log_likelihood(probs.get_all(p), priors_by_bin);
    LOG(DEBUG) << "Node " << d->get_ape_index() << " Sigma^2:" << sigsqd << " Score (-lnL): " << lnl;
    return -lnl;
}

/**
 * @brief Returns the maximum value to be used for sigma^2 optimization.
 *
 * This function iterates through the provided map of sigma values for each clade,
 * finds the maximum sigma^2 value, and returns either 100 times this value or 20.0,
 * whichever is smaller. This is used to set an upper bound for the optimizer when
 * searching for the optimal sigma^2 for a branch.
 *
 * @param sigmas A map from clade pointers to pairs of (sigma^2, auxiliary value).
 * @return The maximum allowed value for sigma^2 during optimization.
 */
double get_optimizer_max(clademap<std::pair<double, double>>& sigmas)
{
    const double default_max = 20.0;
    double max_sigma = 0.0;
    for (const auto& kv : sigmas) {
        if (kv.second.first > max_sigma) {
            max_sigma = kv.second.first;
        }
    }
    if (max_sigma == 0.0) {
        return default_max;
    }
    return std::min(max_sigma * 100.0, default_max);
}

/* Init all branches with a sigma
To calculate AF:
        ASV[B] = get_ASV(childB branch length, sigma[B], childB init)
        optimize ss:
                ASV[A] = get_ASV(childA branch length, ss, childA init)
                ASV[F] = ASV[AF] * ASV[BF]
                likelihood = ASV[F] * prior


To calculate BF:
        ASV[BF] = optimized value of get_ASV(childA bl, childB bl, sigma, ASV[AF], childB init)
To calculate GF:
        ASV[GC] = get_ASV(childC branch length, childF branch length, sigma_init, childC init, ASV[AF] * ASV[BF])
        ASV[GF] = optimized value of get_ASV(childC bl, childF bl, sigma, ASV[GC], childC init)
 */
double freerate_global_model::optimize_sigmas(const user_data& ud, const clademap<prior>& priors)
{
    matrix_cache cache;

    transcript_clade_map<optional_probabilities> probs;

    const double optimizer_max = get_optimizer_max(_sigmas);
    init_tips(ud, probs, cache);
    vector<int> iteration_node_order;
    for_each(ud.p_tree->reverse_level_begin(), ud.p_tree->reverse_level_end(), [&](const clade* p) {
        if (!p->is_leaf())
        {
            auto priors_by_bin = get_priors(cache, ud.bounds, &priors.at(p));
            cladevector descendants(p->descendant_begin(), p->descendant_end());
            shuffle(descendants.begin(), descendants.end(), randomizer_engine);  
            for (auto d : descendants)
            {
                using boost::math::tools::brent_find_minima;

                LOG(DEBUG) << "Optimizing node " << d->get_ape_index() << " with sibling sigma^2 " << _sigmas[get_sibling(d)].first;
                std::pair<double, double> r = brent_find_minima([&](double sigsqd) {
                return compute_node_likelihood(d, probs, _sigmas, priors_by_bin, sigsqd, cache, ud);
                                    }, 0.0, optimizer_max, 15);
                _sigmas[d] = r;
                iteration_node_order.push_back(d->get_ape_index());
                LOG(INFO) << "Node " << d->get_ape_index() << " Sigma^2:" << r.first << " Score (-lnL): " << std::setw(15) << std::setprecision(14) << r.second;
            }
        }
    });
    _node_optimization_order.push_back(iteration_node_order);
    auto root_priors = get_priors(cache, ud.bounds, &priors.at(ud.p_tree));
    auto result = -get_log_likelihood(probs.get_all(ud.p_tree), root_priors);
    LOG(INFO) << "Final tree score (-lnL): " << std::setw(15) << std::setprecision(14) << result;
    return result;

    /* CODE FOR OPTIMIZING SIBLING PAIRS SIMULTAENOUSLY (instead of based off of each other). 
    // Not currently used but perhaps useful in the future
    if (descendants.size() == 2)
    {
        auto d1 = descendants[0];
        auto d2 = descendants[1];

        // Save the state before optimizing either sibling
        auto old_d1 = _sigmas[d1];
        auto old_d2 = _sigmas[d2];

        LOG(DEBUG) << "Optimizing node " << d->get_ape_index() << " with sibling sigma^2 " << _sigmas[get_sibling(d)].first;
        // std::pair<double, double> r = brent_find_minima([&](double sigsqd) {
        //     return compute_node_likelihood(d, probs, _sigmas, priors_by_bin, sigsqd, cache, ud);
        // }, 0.0, optimizer_max, 15);
        auto r1 = brent_find_minima([&](double sigsqd) { 
            return compute_node_likelihood(d1, probs, _sigmas, priors_by_bin, sigsqd, cache, ud);
        }, 0.0, optimizer_max, 15);

        // Restore exact pre-pair state
        _sigmas[d1] = old_d1;
        _sigmas[d2] = old_d2;

        auto r2 = brent_find_minima([&](double sigsqd) {
            return compute_node_likelihood(d2, probs, _sigmas, priors_by_bin, sigsqd, cache, ud);
        },0.0, optimizer_max, 15);
        
        _sigmas[d1] = r1;
        _sigmas[d2] = r2;
        iteration_node_order.push_back(d1->get_ape_index());
        iteration_node_order.push_back(d2->get_ape_index());
        LOG(INFO) << "Node " << d1->get_ape_index() << " Sigma^2:" << r1.first << " Score (-lnL): " << std::setw(15) << std::setprecision(14) << r1.second;
        LOG(INFO) << "Node " << d2->get_ape_index() << " Sigma^2:" << r2.first << " Score (-lnL): " << std::setw(15) << std::setprecision(14) << r2.second;
    }
    */
}

post_order_transversal::distance_matrix invert_matrix(
    const post_order_transversal::distance_matrix& correlation_matrix)
{
    post_order_transversal::distance_matrix inverted;
    for (const auto& kv : correlation_matrix) {
        inverted[std::make_pair(kv.first.first, kv.first.second)] = 1.0 - kv.second;
    }
    return inverted;
}

void freerate_global_model::initialize_sigmas(const clade* p_tree, const transcript_vector& transcripts)
{
    _root_ape_index = p_tree->get_ape_index();
    ostringstream diagnostics;

    post_order_transversal::branch_weight_map raw_branch_weights;
    double normalization_mean = 0.0;
    bool branch_weights_available = false;

    if (transcripts.size() > 1)
    {
        auto correlation = spearman_correlation_by_species(transcripts);
        auto distances = invert_matrix(correlation);

        diagnostics << "Pairwise quantities before fixed-topology distance fitting:\n";
        diagnostics << "Species 1\tSpecies 2\tSpearman correlation\tInput distance (1 - correlation)\n";
        for (const auto& pair : correlation)
        {
            diagnostics << pair.first.first << "\t" << pair.first.second << "\t"
                        << pair.second << "\t" << distances.at(pair.first) << "\n";
        }

        post_order_transversal fitter(distances, transcripts[0].get_species(), p_tree);
        raw_branch_weights = fitter.fit_branch_weights();

        double branch_weight_sum = 0.0;
        size_t branch_count = 0;
        for (const auto& kv : raw_branch_weights)
        {
            branch_weight_sum += kv.second;
            ++branch_count;
        }

        normalization_mean = branch_count > 0 ? branch_weight_sum / static_cast<double>(branch_count): 0.0;

        if (!(normalization_mean > 0.0) || !std::isfinite(normalization_mean))
            throw std::runtime_error("Fixed-topology branch-weight normalization mean must be positive and finite.");

        branch_weights_available = true;

        diagnostics << "\nRaw fixed-topology branch weights:\n";
        for_each(p_tree->reverse_level_begin(), p_tree->reverse_level_end(), [&](const clade* node) {
            if (!node->is_root())
                diagnostics << "Node " << node->get_ape_index()
                            << " (" << node->get_taxon_name() << "):"
                            << raw_branch_weights.at(node) << "\n";
        });

        diagnostics << "\nUser topology with raw fitted branch weights:\n";
        p_tree->write_newick(diagnostics, [&](std::ostream& ost, const clade* node) {
            ost << node->get_taxon_name();
            if (!node->is_root())
                ost << ":" << raw_branch_weights.at(node);
        });
        diagnostics << ";\n";

        diagnostics << "\nUser topology with normalized fitted branch weights:\n";
        p_tree->write_newick(diagnostics, [&](std::ostream& ost, const clade* node) {
            ost << node->get_taxon_name();
            if (!node->is_root())
                ost << ":" << raw_branch_weights.at(node) / normalization_mean;
        });
        diagnostics << ";\n";
    }
    else
    {
        diagnostics << "Fixed-topology distance-fitting input quantities unavailable: "
                    << "at least two transcripts are required.\n";
        diagnostics << "\nRaw fixed-topology branch weights:\nNot computed.\n";
    }

    double distmean = compute_distribution_mean(p_tree, transcripts);
    LOG(DEBUG) << "Distribution mean: " << distmean;

    diagnostics << "\nQuantities used to scale fixed-topology branch weights:\n";
    diagnostics << "Normalization mean branch weight: ";
    if (branch_weights_available)
        diagnostics << normalization_mean << "\n";
    else
        diagnostics << "N/A (not computed)\n";

    diagnostics << "Expression distribution mean: " << distmean << "\n";
    diagnostics << "Starting sigma2 = (raw fitted weight / normalization mean) "
                << "* expression distribution mean\n";

    _initial_sigmas.clear();
    map<int, tuple<double, double, double>> node_conversions;

    for_each(p_tree->reverse_level_begin(), p_tree->reverse_level_end(), [&](const clade* p) {
        double raw_weight = 0.0;
        double normalized_weight = 0.0;

        if (p->is_root() || !branch_weights_available)
        {
            _sigmas[p] = pair<double,double>(distmean, -1);
        }
        else
        {
            raw_weight = raw_branch_weights.at(p);
            normalized_weight = raw_weight / normalization_mean;
            const double starting_sigma = distmean * normalized_weight;
            _sigmas[p] = pair<double,double>(starting_sigma, -1);
        }

        if (!p->is_root())
            node_conversions[p->get_ape_index()] =
                make_tuple(raw_weight, normalized_weight, _sigmas[p].first);

        _initial_sigmas[p] = _sigmas[p].first;
        string name = p->is_leaf() ? " (" + p->get_taxon_name() + ")" : "";
        LOG(DEBUG) << "Initial sigma for Node " << p->get_ape_index()
                   << name << " set to " << _sigmas[p].first;
    });

    diagnostics << "\nBoth sides of the conversion for every node:\n";
    diagnostics << "Node\tRaw fitted weight\tNormalized fitted weight\tStarting sigma2\n";
    for (const auto& conversion : node_conversions)
    {
        diagnostics << conversion.first << "\t";
        if (branch_weights_available)
            diagnostics << get<0>(conversion.second) << "\t" << get<1>(conversion.second);
        else
            diagnostics << "N/A\tN/A";
        diagnostics << "\t" << get<2>(conversion.second) << "\n";
    }

    diagnostics << _root_ape_index << "\tN/A\tN/A\t"
                << _sigmas[p_tree].first << " (root; no branch)\n";

    _rate_initialization_diagnostics = diagnostics.str();

    /// Temporary per-node starting sigma2 overrides using true simulated values - aka all node override by different nodes (15species tree used here)
    // std::map<int, double> sigma_overrides = {
    //     // Terminal branches
    //     {1,  0.00607007671608901},     // sp15
    //     {2,  0.00793198298269921},     // sp14
    //     {3,  0.00410849686238474},     // sp13
    //     {4,  0.00824843423724581},     // sp12
    //     {5,  0.00157504489447118},     // sp11
    //     {6,  0.00607125348964627},     // sp10
    //     {7,  0.000132719008770814},    // sp9
    //     {8,  0.00263743344928474},     // sp8
    //     {9,  0.00365977949232339},     // sp7
    //     {10, 0.00735185557124891},     // sp6
    //     {11, 0.00713315946070831},     // sp5
    //     {12, 0.00597585135660623},     // sp4
    //     {13, 0.00423212673256711},     // sp3
    //     {14, 0.00531275408088201},     // sp2
    //     {15, 0.00107834895489983},     // sp1
    //     // Node 16 is the root -- no incoming branch, so skip it
    //     // Internal branches
    //     {17, 0.00570082642853937},
    //     {18, 9.14694635183941E-05},
    //     {19, 0.00630278845310634},
    //     {20, 0.0083712220636209},
    //     {21, 0.00652326566471579},
    //     {22, 0.00686240082940238},
    //     {23, 0.009157072383638},
    //     {24, 0.00128613027012676},
    //     {25, 0.000143131817394164},
    //     {26, 0.00296419070917304},
    //     {27, 0.00331972863241487},
    //     {28, 0.00317062552505903},
    //     {29, 0.00369014915966432}
    // };
    // for (auto& entry : _sigmas)
    // {
    //     int node_id = entry.first->get_ape_index();
    //     auto it = sigma_overrides.find(node_id);
    //     if (it != sigma_overrides.end())
    //     {
    //         entry.second.first = it->second;
    //         _initial_sigmas[entry.first] = it->second;
    //         LOG(INFO)
    //             << "Temporary true starting sigma2 override: Node "
    //             << node_id
    //             << " = "
    //             << it->second;
    //     }
    // }
    // /// end temporary per-node overrides

    // /// Temporarily override the starting sigma for node 1 with the value from node 13 - aka single node override
    // // auto node_1 = find_if(_sigmas.begin(), _sigmas.end(), [](const pair<const clade*, pair<double, double>>& entry) {
    // //     return entry.first->get_ape_index() == 1;
    // // });
    // // auto node_13 = find_if(_sigmas.begin(), _sigmas.end(), [](const pair<const clade*, pair<double, double>>& entry) {
    // //     return entry.first->get_ape_index() == 13;
    // // });
    // // if (node_1 != _sigmas.end() && node_13 != _sigmas.end())
    // // {
    // //     node_1->second.first = node_13->second.first;
    // //     _initial_sigmas[node_1->first] = node_13->second.first;
    // //     LOG(INFO) << "Temporary starting sigma2 override: Node 1 set to Node 13 value " << node_13->second.first;
    // // }
    // /// end of temporary override for node 1

    /// Temporarily set everything to 0.001 or 0.001283 (CAGEE o^2 when normal non-gfr run ) aka all node override by 1 value
    // for (auto& entry : _sigmas)
    // {
    //     entry.second.first = 0.001;
    //     _initial_sigmas[entry.first] = 0.001;
    // }
    /// end of temporary override for all sigmas

    LOG(DEBUG) << "Initial sigmas set using fixed-topology postorder distance fitting";
}

double freerate_global_model::infer_transcript_likelihoods(const user_data& ud, const sigma_squared*p_sigma)
{
    using clock = std::chrono::steady_clock;
    const auto before = clock::now();

    _root_ape_index = ud.p_tree->get_ape_index();
    _node_optimization_order.clear();

    auto priors = compute_tree_priors(ud.p_tree, ud.gene_transcripts, _values_are_ratios);
    for (auto& a : priors)
    {
        LOG(DEBUG) << "Node " << a.first->get_ape_index() << " Prior: " << a.second;
    }
    initialize_sigmas(ud.p_tree, ud.gene_transcripts);

    double score = 100;
    for (int i = 0; i<_optimizer_params.max_iterations; ++i)
    {
        LOG(INFO) << "Iteration " << i+1;
        LOG(INFO) << "Max iterations: " << _optimizer_params.max_iterations;
        LOG(INFO) << "Likelihood improvement threshold: " << _optimizer_params.likelihood_improvement_threshold;
        _monitor.Event_InferenceAttempt_Started();
        double lnl = optimize_sigmas(ud, priors);
        if (abs(score - lnl) < _optimizer_params.likelihood_improvement_threshold)
            break;
        score = lnl;
    }

    _duration = std::chrono::duration_cast<std::chrono::seconds>(clock::now() - before);
    cout << "Time: " << std::chrono::duration_cast<std::chrono::hours>(_duration).count() << "H"
         << " " << std::chrono::duration_cast<std::chrono::minutes>(_duration).count() % 60 << "M"
         << " " << std::chrono::duration_cast<std::chrono::seconds>(_duration).count() % 60 << "S" << endl;

    return score;
}

sigma_optimizer_scorer* freerate_global_model::get_sigma_optimizer(const user_data& data, const std::vector<std::string>& sample_groups)
{
    return nullptr;
}

class freerate_global_reconstruction : public reconstruction
{
public:
    freerate_global_reconstruction(const user_data& ud, matrix_cache* p_calc) : reconstruction(ud.gene_transcripts) {};
    virtual ~freerate_global_reconstruction() {};

    transcript_clade_map<node_reconstruction> _reconstructions;

    virtual node_reconstruction get_internal_node_value(const gene_transcript& transcript, const clade* c) const override
    {
        if (!_reconstructions.find(&transcript, c))
            throw missing_expression_value(transcript.id(), "");

        return _reconstructions.get(&transcript, c);
    }
};

void compute_transcript_likelihoods(const clade* d, const gene_transcript& transcript, const matrix_cache& cache, transcript_clade_map<optional_probabilities>& probs, const clademap<std::pair<double, double>>& sigmas)
{
    if (d->is_root())
        return;

    auto p = d->get_parent();
    probs.get(&transcript, p).reserve(cache.create_vector());

    auto sib = get_sibling(d);

    auto& node_probs = probs.get(&transcript, d);
    auto& parent_probs = probs.get(&transcript, p);
    auto& sib_probs = probs.get(&transcript, sib);

    if (node_probs.hasValue() || sib_probs.hasValue())
    {
        parent_probs.setOne();
    }

    if (node_probs.hasValue())
    {
        const MatrixXd& m = cache.get_matrix(d->get_branch_length(), sigmas.at(d).first);
        VectorXd result = m * node_probs.probabilities();
        parent_probs.multiply_elements(result);
    }
    if (sib_probs.hasValue())
    {
        const MatrixXd& m = cache.get_matrix(sib->get_branch_length(), sigmas.at(sib).first);
        VectorXd result = m * sib_probs.probabilities();
        parent_probs.multiply_elements(result);
    }
}

extern node_reconstruction get_value(const VectorXd& likelihood, boundaries bounds);

reconstruction* freerate_global_model::reconstruct_ancestral_states(const user_data& ud, matrix_cache *p_calc)
{
    std::vector<double> sigma_values;
    sigma_values.reserve(_sigmas.size());
    for (const auto& kv : _sigmas) {
        sigma_values.push_back(kv.second.first);
    }
    p_calc->precalculate_matrices(sigma_values, ud.p_tree->get_branch_lengths(), ud.bounds);

    auto result = new freerate_global_reconstruction(ud, p_calc);

    transcript_clade_map<optional_probabilities> probs;

    init_tips(ud, probs, *p_calc);

    for (auto& transcript : ud.gene_transcripts)
    {
        for_each(ud.p_tree->reverse_level_begin(), ud.p_tree->reverse_level_end(), [&](const clade* c) {
            compute_transcript_likelihoods(c, transcript, *p_calc, probs, _sigmas);
            auto& p = probs.get(&transcript, c);
            if (!c->is_leaf() && p.hasValue())
                result->_reconstructions.set(&transcript, c, get_value(p.probabilities(), ud.bounds));
        });
    }

    return result;
}

void freerate_global_model::write_extra_vital_statistics(std::ostream& ost)
{
    ost << "Computed sigma2 by node:\n";
    vector<pair<int,double>> sorted;
    transform(_sigmas.begin(), _sigmas.end(), back_inserter(sorted), [](const pair<const clade*, pair<double, double>>& a) { return make_pair(a.first->get_ape_index(), a.second.first); });
    sort(sorted.begin(), sorted.end(), [](const pair<int, double>& a, const pair<int, double>& b) { return a.first < b.first; });
    for (auto& a : sorted)
    {
        if (a.first == _root_ape_index)
            continue;

        ost << a.first << ":" << a.second << "\n";
    }

    if (!sorted.empty()) {
        // Find minimum value
        double min_sigma = sorted[0].second;
        for (const auto& a : sorted) {
            if (a.second < min_sigma) min_sigma = a.second;
        }
        // Count occurrences
        int count = 0;
        for (const auto& a : sorted) {
            if (a.second == min_sigma) ++count;
        }
        ost << "Minimum sigma2: " << min_sigma << " occurred " << count << " times\n";
    }

    ost << "Starting sigma2 by node:\n";
    vector<pair<int,double>> initial_sorted;
    transform(_initial_sigmas.begin(), _initial_sigmas.end(), back_inserter(initial_sorted), [](const pair<const clade*, double>& a) { return make_pair(a.first->get_ape_index(), a.second); });
    sort(initial_sorted.begin(), initial_sorted.end(), [](const pair<int, double>& a, const pair<int, double>& b) { return a.first < b.first; });
    for (const auto& a : initial_sorted)
    {
        if (a.first == _root_ape_index)
            continue;

        ost << a.first << ":" << a.second << "\n";
    }
}

void freerate_global_model::write_sigma2_values(std::ostream& starting, std::ostream& ending)
{
    vector<pair<int,double>> initial_sorted;
    transform(_initial_sigmas.begin(), _initial_sigmas.end(), back_inserter(initial_sorted), [](const pair<const clade*, double>& a) {
        return make_pair(a.first->get_ape_index(), a.second);
    });
    sort(initial_sorted.begin(), initial_sorted.end(), [](const pair<int, double>& a, const pair<int, double>& b) {
        return a.first < b.first;
    });
    for (const auto& value : initial_sorted)
    {
        if (value.first != _root_ape_index)
            starting << value.second << ",\n";
    }

    vector<pair<int,double>> final_sorted;
    transform(_sigmas.begin(), _sigmas.end(), back_inserter(final_sorted), [](const pair<const clade*, pair<double, double>>& a) {
        return make_pair(a.first->get_ape_index(), a.second.first);
    });
    sort(final_sorted.begin(), final_sorted.end(), [](const pair<int, double>& a, const pair<int, double>& b) {
        return a.first < b.first;
    });
    for (const auto& value : final_sorted)
    {
        if (value.first != _root_ape_index)
            ending << value.second << ",\n";
    }
}

void freerate_global_model::write_ending_sigma2_node_names(std::ostream& ost)
{
    vector<const clade*> nodes;
    transform(_sigmas.begin(), _sigmas.end(), back_inserter(nodes), [](const pair<const clade*, pair<double, double>>& a) {
        return a.first;
    });
    sort(nodes.begin(), nodes.end(), [](const clade* a, const clade* b) {
        return a->get_ape_index() < b->get_ape_index();
    });
    for (const auto* node : nodes)
    {
        if (node->get_ape_index() != _root_ape_index)
            ost << node->get_ape_index() << ",\n";
    }
}

void freerate_global_model::write_node_optimization_order(std::ostream& ost)
{
    for (const auto& iteration : _node_optimization_order)
    {
        ost << "[";
        for (size_t i = 0; i < iteration.size(); ++i)
        {
            if (i > 0)
                ost << ", ";
            ost << iteration[i];
        }
        ost << "]\n";
    }
}

void freerate_global_model::write_rate_initialization_diagnostics(std::ostream& ost)
{
    ost << _rate_initialization_diagnostics;
}



TEST_CASE("freerate_model")
{
    new freerate_global_model(false, optimizer_parameters());
}

TEST_CASE("freerate_model optimizes a branch length")
{
    freerate_global_model m(false, optimizer_parameters());

    user_data ud;
    ud.p_sigma = NULL;
    ud.p_prior = new prior("uniform", 0.0, 1.0);
    ud.p_tree = parse_newick("(A:1,B:1);");
    ud.bounds = boundaries(0, 5);
    ud.gene_transcripts.push_back(gene_transcript("TestFamily1", "", ""));
    ud.gene_transcripts[0].set_expression_value("A", 1);
    ud.gene_transcripts[0].set_expression_value("B", 2);

    m.infer_transcript_likelihoods(ud, nullptr);
    ostringstream node_order;
    m.write_node_optimization_order(node_order);
    CHECK(node_order.str().find("[1, 2]") != string::npos
        || node_order.str().find("[2, 1]") != string::npos);
}

TEST_CASE("get_log_likelihood")
{
    ASV asv(1);
    Eigen::VectorXd v(5);
    v.setOnes();
    asv[0].set(v);
    auto lnl = get_log_likelihood(asv, vector<double>({ 1.0, 1.0, 1.0, 1.0, 1.0 }));
    CHECK_EQ(doctest::Approx(1.60944), lnl);
}

#define CHECK_STREAM_CONTAINS(x,y) CHECK_MESSAGE(x.str().find(y) != std::string::npos, x.str())

TEST_CASE("write_extra_vital_statistics writes a sigma for each internal node")
{
    user_data ud;
    ud.p_sigma = NULL;
    ud.p_prior = new prior("gamma", 0.375, 1600.0);
    ud.p_tree = parse_newick("((E:0.36,D:0.30)H:1.00,(C:0.85,(A:0.59,B:0.35)F:0.42)G:0.45)I;");

    ud.bounds = boundaries(0, 5);
    ud.gene_transcripts.push_back(gene_transcript("TestFamily1", "", ""));
    ud.gene_transcripts[0].set_expression_value("A", 0.5);
    ud.gene_transcripts[0].set_expression_value("B", 1);
    ud.gene_transcripts[0].set_expression_value("C", 1.5);
    ud.gene_transcripts[0].set_expression_value("D", 2);
    ud.gene_transcripts[0].set_expression_value("E", 2.5);

    freerate_global_model m(false, optimizer_parameters());
    m.initialize_sigmas(ud.p_tree, ud.gene_transcripts);

    ostringstream ost;
    m.write_extra_vital_statistics(ost);
    CHECK_STREAM_CONTAINS(ost, "Computed sigma2 by node:");
    CHECK_STREAM_CONTAINS(ost, "7:0.428082");
    CHECK_STREAM_CONTAINS(ost, "8:0.428082");
    CHECK_STREAM_CONTAINS(ost, "9:0.428082");
    const auto output = ost.str();
    const auto starting_values_pos = output.find("Starting sigma2 by node:");
    CHECK(starting_values_pos != string::npos);
    if (starting_values_pos != string::npos)
    {
        const auto starting_values = output.substr(starting_values_pos);
        CHECK_MESSAGE(starting_values.find("7:0.428082") != string::npos, starting_values);
        CHECK_MESSAGE(starting_values.find("8:0.428082") != string::npos, starting_values);
        CHECK_MESSAGE(starting_values.find("9:0.428082") != string::npos, starting_values);
    }
}

TEST_CASE("get_parent_likelihood")
{
    user_data ud;
    ud.p_sigma = nullptr;
    ud.p_prior = new prior("uniform", 0.0, 100.0);
    ud.p_tree = parse_newick("(A:1,B:1);");
    ud.bounds = boundaries(0, 5);
    ud.gene_transcripts.push_back(gene_transcript("TestFamily1", "", ""));
    ud.gene_transcripts[0].set_expression_value("A", 1);
    ud.gene_transcripts[0].set_expression_value("B", 2);

    matrix_cache cache;
    transcript_clade_map<optional_probabilities> probs;
    const clade* p = ud.p_tree;
    const clade* sib = get_sibling(*p->descendant_begin());
    const clade* d = *p->descendant_begin();
    auto transcript = &ud.gene_transcripts[0];
    probs.get(transcript, d).reserve(cache.create_vector());
    probs.get(transcript, d).initialize(transcript->get_expression_value("A"), ud.bounds);
    probs.get(transcript, sib).reserve(cache.create_vector());
    probs.get(transcript, sib).initialize(transcript->get_expression_value("B"), ud.bounds);

    vector<double> priors_by_bin = get_priors(cache, ud.bounds, ud.p_prior);
    double sigsqd = 1.0;
    clademap<std::pair<double, double>> sigmas;
    sigmas[sib]= pair<double,double>(1.5, -1.0);

    double likelihood = compute_node_likelihood(d, probs, sigmas, priors_by_bin, sigsqd, cache, ud);

    CHECK_EQ(doctest::Approx(8.07594), likelihood);
}

TEST_CASE("compute_transcript_likelihoods")
{
    // Setup user_data and tree
    user_data ud;
    ud.p_sigma = nullptr;
    ud.p_prior = new prior("uniform", 0.0, 10.0);
    ud.p_tree = parse_newick("(A:1,B:1);");
    ud.bounds = boundaries(0, 5);

    // Add a gene transcript with values for A and B
    ud.gene_transcripts.push_back(gene_transcript("TestFamily1", "", ""));
    ud.gene_transcripts[0].set_expression_value("A", 1.0);
    ud.gene_transcripts[0].set_expression_value("B", 2.0);

    // Prepare matrix_cache and ASV probabilities
    matrix_cache cache;
    cache.precalculate_matrices({1,1}, ud.p_tree->get_branch_lengths(), ud.bounds);
    transcript_clade_map<optional_probabilities> probs;
    const clade* p = ud.p_tree;
    const clade* d = *p->descendant_begin();
    const clade* sib = get_sibling(d);

    for (const auto& transcript : ud.gene_transcripts)
    {
        probs.get(&transcript, d).reserve(cache.create_vector());
        probs.get(&transcript, d).initialize(transcript.get_expression_value("A"), ud.bounds);
        probs.get(&transcript, sib).reserve(cache.create_vector());
        probs.get(&transcript, sib).initialize(transcript.get_expression_value("B"), ud.bounds);
    }
    
    // Setup sigmas for both children
    clademap<std::pair<double, double>> sigmas;
    sigmas[d] = std::make_pair(1.0, -1.0);
    sigmas[sib] = std::make_pair(1.0, -1.0);

    // Compute transcript likelihoods for gene 0
    auto t = &ud.gene_transcripts[0];
    compute_transcript_likelihoods(d, *t, cache, probs, sigmas);

    // Check that parent probabilities are set (should not be empty)
    CHECK(probs.get(t,p).hasValue());
    // Optionally, check that the probabilities vector is not all zeros
    auto v = probs.get(t,p).probabilities();
    bool nonzero = false;
    for (int i = 0; i < v.size(); ++i) {
        if (v[i] != 0.0) {
            nonzero = true;
            break;
        }
    }
    CHECK(nonzero);

}

TEST_CASE("reconstruct_ancestral_states")
{
    user_data ud;
    ud.p_tree = parse_newick("((A:1,B:1):1,(C:1,D:1):1);");
    ud.gene_transcripts.push_back(gene_transcript("TestFamily1", "", ""));
    ud.gene_transcripts[0].set_expression_value("A", 1);
    ud.gene_transcripts[0].set_expression_value("B", 2);
    ud.gene_transcripts[0].set_expression_value("C", 5);
    ud.gene_transcripts[0].set_expression_value("D", 6);
    ud.gene_transcripts.push_back(gene_transcript("TestFamily2", "", ""));
    ud.gene_transcripts[1].set_expression_value("A", 3);
    ud.gene_transcripts[1].set_expression_value("B", 4);
    ud.gene_transcripts[1].set_expression_value("C", 7);
    ud.gene_transcripts[1].set_expression_value("D", 8);
    ud.bounds = boundaries(0, 20);
    sigma_squared sl(0.05);
    ud.p_sigma = &sl;

    freerate_global_model model(false, optimizer_parameters());
    model.initialize_sigmas(ud.p_tree, ud.gene_transcripts);

    matrix_cache calc;

    std::unique_ptr<freerate_global_reconstruction> rec(
        dynamic_cast<freerate_global_reconstruction*>(model.reconstruct_ancestral_states(ud, &calc))
    );

    // Two families * threee internal nodes = 6 reconstructions
    CHECK_EQ(6, rec->_reconstructions.count());
}

TEST_CASE("get_optimizer_max returns 20 if 100 * largest sigma is above that")
{
    clade a,b,c;
    clademap<std::pair<double, double>> sigmas;
    sigmas[&a] = std::make_pair(0.2, -1);
    sigmas[&b] = std::make_pair(0.3, -1);
    sigmas[&c] = std::make_pair(0.4, -1);

    CHECK_EQ(doctest::Approx(20.0), get_optimizer_max(sigmas));
}

TEST_CASE("get_optimizer_max returns 100 * largest sigma if that is below 20")
{
    clade a,b,c;
    clademap<std::pair<double, double>> sigmas;
    sigmas[&a] = std::make_pair(0.02, -1);
    sigmas[&b] = std::make_pair(0.03, -1);
    sigmas[&c] = std::make_pair(0.04, -1);

    CHECK_EQ(doctest::Approx(4.0), get_optimizer_max(sigmas));
}

TEST_CASE("invert_matrix")
{
    post_order_transversal::distance_matrix matrix;
    matrix[std::make_pair("A", "B")] = 0.1;
    matrix[std::make_pair("A", "C")] = 0.2;
    matrix[std::make_pair("B", "C")] = 0.3;

    post_order_transversal::distance_matrix inverted = invert_matrix(matrix);

    CHECK_EQ(inverted[std::make_pair("A", "B")], 0.9);
    CHECK_EQ(inverted[std::make_pair("A", "C")], 0.8);
    CHECK_EQ(inverted[std::make_pair("B", "C")], 0.7);
}

TEST_CASE("initialize_sigmas sets initial sigma values based on distance matrix")
{
    unique_ptr<clade> tree(parse_newick("((A:1,B:1):1,(C:1,D:1):1);"));
    vector<gene_transcript> transcripts;

    gene_transcript t1("Gene1", "", "");
    t1.set_expression_value("A", 1.0);
    t1.set_expression_value("B", 2.0);
    t1.set_expression_value("C", 3.0);
    t1.set_expression_value("D", 4.0);
    transcripts.push_back(t1);  

    gene_transcript t2("Gene2", "", "");
    t2.set_expression_value("A", 2.0);
    t2.set_expression_value("B", 3.0);
    t2.set_expression_value("C", 0.5);
    t2.set_expression_value("D", 2.5);
    transcripts.push_back(t2);

    freerate_global_model m(false, optimizer_parameters());
    m.initialize_sigmas(tree.get(), transcripts);

    ostringstream ost;
    m.write_extra_vital_statistics(ost);
    CHECK_STREAM_CONTAINS(ost, "Computed sigma2 by node:");
    CHECK_STREAM_CONTAINS(ost, "Starting sigma2 by node:");

    ostringstream starting_values_file;
    ostringstream ending_values_file;
    m.write_sigma2_values(starting_values_file, ending_values_file);
    CHECK(starting_values_file.str().find(':') == string::npos);
    CHECK(ending_values_file.str().find(':') == string::npos);
    CHECK(ending_values_file.str() == starting_values_file.str());

    // The fixed-topology fitter is constrained to non-negative branch weights,
    // so every derived starting sigma2 must also be non-negative.
    istringstream starting_stream(starting_values_file.str());
    string token;
    int number_of_starting_values = 0;
    while (getline(starting_stream, token, ','))
    {
        if (token.find_first_not_of(" \t\r\n") == string::npos)
            continue;
        const double value = stod(token);
        CHECK(value >= 0.0);
        ++number_of_starting_values;
    }
    CHECK(number_of_starting_values > 0);

    ostringstream initialization_diagnostics;
    m.write_rate_initialization_diagnostics(initialization_diagnostics);
    CHECK(initialization_diagnostics.str().find("Pairwise quantities before fixed-topology distance fitting:") != string::npos);
    CHECK(initialization_diagnostics.str().find("User topology with raw fitted branch weights:\n") != string::npos);
    CHECK(initialization_diagnostics.str().find("Raw fixed-topology branch weights:") != string::npos);
    CHECK(initialization_diagnostics.str().find("User topology with normalized fitted branch weights:\n") != string::npos);
    CHECK(initialization_diagnostics.str().find("(A:") != string::npos);
    CHECK(initialization_diagnostics.str().find(";\n") != string::npos);
    CHECK(initialization_diagnostics.str().find("Normalization mean branch weight:") != string::npos);
    CHECK(initialization_diagnostics.str().find("Expression distribution mean:") != string::npos);
    CHECK(initialization_diagnostics.str().find("Both sides of the conversion for every node:") != string::npos);
    CHECK(initialization_diagnostics.str().find("5\t") != string::npos);
    CHECK(initialization_diagnostics.str().find("\tN/A\tN/A\t") != string::npos);

    ostringstream ending_node_names_file;
    m.write_ending_sigma2_node_names(ending_node_names_file);
    CHECK(ending_node_names_file.str() == "5,\n6,\n7,\n");

}