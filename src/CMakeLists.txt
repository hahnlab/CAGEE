target_sources(cagee PRIVATE cagee.cpp DiffMat.cpp core.cpp gamma_core.cpp sigma.cpp optimizer_scorer.cpp user_data.cpp)
target_sources(cagee PRIVATE arguments.cpp easylogging++.cpp reconstruction.cpp prior.cpp discretized_gamma.cpp)
target_sources(cagee PRIVATE base_model.cpp error_model.cpp gene_transcript.cpp matrix_cache.cpp inference_pruner.cpp)
target_sources(cagee PRIVATE execute.cpp gpu_multiplier.cpp blas_multiplier.cpp root_equilibrium_distribution.cpp)
target_sources(cagee PRIVATE clade.cpp io.cpp optimizer.cpp simulator.cpp newick_ape_loader.cpp replicate_model.cpp)
#target_sources(cagee PRIVATE freerate_paired_model.cpp freerate_global_model.cpp spearman.cpp fitch_margoliash.cpp)
target_sources(cagee PRIVATE freerate_paired_model.cpp freerate_global_model.cpp spearman.cpp post_order_transversal.cpp)


target_sources(tests PRIVATE cagee.cpp DiffMat.cpp core.cpp gamma_core.cpp sigma.cpp optimizer_scorer.cpp user_data.cpp)
target_sources(tests PRIVATE arguments.cpp easylogging++.cpp reconstruction.cpp prior.cpp discretized_gamma.cpp)
target_sources(tests PRIVATE base_model.cpp error_model.cpp gene_transcript.cpp matrix_cache.cpp inference_pruner.cpp)
target_sources(tests PRIVATE execute.cpp gpu_multiplier.cpp blas_multiplier.cpp root_equilibrium_distribution.cpp)
target_sources(tests PRIVATE clade.cpp io.cpp optimizer.cpp simulator.cpp newick_ape_loader.cpp replicate_model.cpp)
#target_sources(tests PRIVATE freerate_paired_model.cpp freerate_global_model.cpp spearman.cpp fitch_margoliash.cpp)
target_sources(tests PRIVATE freerate_paired_model.cpp freerate_global_model.cpp spearman.cpp post_order_transversal.cpp)

target_sources(diffmat_precalc PRIVATE DiffMat.cpp easylogging++.cpp blas_multiplier.cpp)
