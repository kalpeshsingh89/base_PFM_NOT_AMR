
#include "Elasticity.h"

void Elasticity::refine_mesh()

{
    // ============================================================
    // STEP 0: SANITIZE COARSE SOLUTIONS (ABSOLUTELY REQUIRED)
    // ============================================================
    // Hanging node violations will crash SolutionTransfer.
    {
        AffineConstraints<double> old_constraints;
        old_constraints.clear();
        DoFTools::make_hanging_node_constraints(dof_handler, old_constraints);
        old_constraints.close();
        old_constraints.distribute(u_solution);

        // Hanging node violations will crash SolutionTransfer.
        AffineConstraints<double> old_phi_constraints;
        old_phi_constraints.clear();
        DoFTools::make_hanging_node_constraints(phi_dof_handler, old_phi_constraints);
        old_phi_constraints.close();
        old_phi_constraints.distribute(phi_solution);

    }
    // ============================================================
    // STEP 1: CLEAR OLD FLAGS
    // ============================================================
    triangulation.clear_user_flags();
    for (auto &cell : triangulation.active_cell_iterators())
    {
        cell->clear_refine_flag();
        cell->clear_coarsen_flag();
    }
    // ============================================================
    // STEP 2: FRONT-TRACKING PARAMETERS (DO NOT TUNE RANDOMLY)
    // ============================================================
    const double phi_low  = 0.15;
    const double phi_high = 0.85;
    const double grad_phi_threshold = 0.8 / lo;   // crack front indicator
    const double h_max = lo / 3.0;                // resolution rule
    // ============================================================
    // STEP 3: FEValues FOR φ AND ∇φ
    // ============================================================
    FEValues<2> phi_fe_values(phi_fe,
                              quadrature_formula,
                              update_values | update_gradients);
    const unsigned int n_q = quadrature_formula.size();
    std::vector<double>        phi_q(n_q);
    std::vector<Tensor<1, 2>>  grad_phi_q(n_q);
    // ============================================================
    // STEP 4: FRONT-TRACKING MARKING LOOP (CORE LOGIC)
    // ============================================================
    for (const auto &cell : phi_dof_handler.active_cell_iterators())
    {
        phi_fe_values.reinit(cell);
        phi_fe_values.get_function_values(phi_solution, phi_q);
        phi_fe_values.get_function_gradients(phi_solution, grad_phi_q);
        bool near_front = false;
        bool in_band    = false;
        for (unsigned int q = 0; q < n_q; ++q)
        {
            if (grad_phi_q[q].norm() > grad_phi_threshold)
                near_front = true;
            if (phi_q[q] > phi_low && phi_q[q] < phi_high)
                in_band = true;
        }
        const double h = cell->diameter();
        // ---------------- FRONT-TRACKING DECISION ----------------
        if ((near_front || in_band) && h > h_max)
            cell->set_refine_flag();
        else if (!near_front && !in_band && h < 2.0 * h_max)
            cell->set_coarsen_flag();
    }
    // ============================================================
    // STEP 5: PREPARE SolutionTransfer
    // ============================================================
    triangulation.prepare_coarsening_and_refinement();
    SolutionTransfer<2, Vector<double>> u_transfer(dof_handler);
    SolutionTransfer<2, Vector<double>> phi_transfer(phi_dof_handler);
    std::vector<const Vector<double> *> u_in   = {&u_solution};
    std::vector<const Vector<double> *> phi_in = {&phi_solution};
    u_transfer.prepare_for_coarsening_and_refinement(u_in);
    phi_transfer.prepare_for_coarsening_and_refinement(phi_in);
    // ============================================================
    // STEP 6: EXECUTE REFINEMENT
    // ============================================================
    triangulation.execute_coarsening_and_refinement();
    // ============================================================
    // STEP 7: REBUILD DoFs AND MATRICES
    // ============================================================
    setup_system();
    // ===========================================================
    // STEP 8: REBUILD CONSTRAINTS ON NEW MESH
    // ============================================================
    AffineConstraints<double> constraints;
    AffineConstraints<double> phi_constraints;
    constraints.clear();
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    constraints.close();
    phi_constraints.clear();
    DoFTools::make_hanging_node_constraints(phi_dof_handler, phi_constraints);
    phi_constraints.close();
    // ============================================================
    // STEP 9: INTERPOLATE SOLUTIONS
    // ============================================================
    Vector<double> u_temp(dof_handler.n_dofs());
    Vector<double> phi_temp(phi_dof_handler.n_dofs());
    std::vector<Vector<double> *> u_out   = {&u_temp};
    std::vector<Vector<double> *> phi_out = {&phi_temp};
    u_transfer.interpolate(u_out);
    phi_transfer.interpolate(phi_out);
    constraints.distribute(u_temp);
    phi_constraints.distribute(phi_temp);
    u_solution   = u_temp;
    phi_solution = phi_temp;
    // ============================================================
    // STEP 10: RESET QUADRATURE POINT HISTORY (MANDATORY)
    // ============================================================
    set_up_qph();
    u_old_solution   = u_solution;
    phi_old_solution = phi_solution;
    std::cout << ">>> Front-tracking AMR complete. DoFs = "
              << dof_handler.n_dofs() << std::endl;
}


