#ifndef FREERATE_GLOBAL_MODEL_H
#define FREERATE_GLOBAL_MODEL_H

#include "core.h"
#include "clade.h"
#include "optimizer.h"
#include <chrono>
#include <string>

class gene_transcript;
typedef const std::vector<gene_transcript> transcript_vector;

class freerate_global_model : public model {

    clademap<std::pair<double, double>> _sigmas;
    clademap<double> _initial_sigmas;
    std::vector<std::vector<int>> _node_optimization_order;
    std::string _rate_initialization_diagnostics;
    bool _values_are_ratios;
    std::chrono::seconds _duration{0};

    double optimize_sigmas(const user_data &ud, const clademap<prior> &priors);
    int _root_ape_index = -1;

    optimizer_parameters _optimizer_params;
public:
    //! Computation or estimation constructor
    freerate_global_model(bool values_are_ratios, optimizer_parameters params);
    
    virtual ~freerate_global_model() {}

    virtual double infer_transcript_likelihoods(const user_data &ud, const sigma_squared *p_sigma) override;

    virtual sigma_optimizer_scorer *get_sigma_optimizer(const user_data &data, const std::vector<std::string> &sample_groups) override;

    virtual reconstruction *reconstruct_ancestral_states(const user_data &ud, matrix_cache *p_calc);

    virtual void write_extra_vital_statistics(std::ostream& ost) override;
    virtual void write_sigma2_values(std::ostream& starting, std::ostream& ending) override;
    virtual void write_ending_sigma2_node_names(std::ostream& ost) override;
    virtual void write_node_optimization_order(std::ostream& ost) override;
    virtual void write_rate_initialization_diagnostics(std::ostream& ost) override;

    virtual std::string get_name() const override { return "FreeRateGlobal"; }

    /// @brief Select initial sigma^2 values for branches of the user-supplied tree.
    /// @details Computes pairwise Spearman correlations across species, converts
    /// them to distances using 1 - correlation, and fits non-negative relative
    /// branch weights directly onto the existing user-tree topology. The topology
    /// is never reconstructed. The fitted branch weights are normalized and scaled
    /// by the expression-distribution mean to obtain starting sigma^2 values.
    /// No ultrametric or molecular-clock assumption is imposed.
    /// @param p_tree The fixed user tree whose branches receive starting sigma^2 values.
    /// @param transcripts The transcripts used to compute pairwise species distances.
    void initialize_sigmas(const clade* p_tree, const transcript_vector& transcripts);
};

#endif
