include { PLOT_SATURATION_PROPORTIONS as PLOTSATURATIONPROPORTIONS  } from '../../../modules/local/plot/saturation/proportions/main'
include { COMPUTE_SATURATION_KINETICS as SATURATIONKINETICS         } from '../../../modules/local/saturation_kinetics/compute/main'


workflow SATURATION_ANALYSIS {

    take:
    groups_mutations
    panel
    full_panel_rich
    expanded_panel
    depths_indv
    omega_mutabilities
    relative_mutability

    main:
    
    PLOTSATURATIONPROPORTIONS(groups_mutations, panel, full_panel_rich, expanded_panel)

    groups_mutations
    .join(depths_indv)
    .join(omega_mutabilities)
    .join(relative_mutability)
    .set { groups_mutations_depths_n_mutability }

    SATURATIONKINETICS(groups_mutations_depths_n_mutability, full_panel_rich, expanded_panel)

    proportion_plots = PLOTSATURATIONPROPORTIONS.out.plots
    proportion_tables = PLOTSATURATIONPROPORTIONS.out.saturation_tables
    kinetics_plots = SATURATIONKINETICS.out.plots
    kinetics_tables = SATURATIONKINETICS.out.table

    emit:
    proportion_plots
    proportion_tables
    kinetics_plots
    kinetics_tables
}