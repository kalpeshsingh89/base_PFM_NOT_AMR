#include "Elasticity.h"

void Elasticity::run()
{
    make_grid();
    setup_system();
    set_up_qph();

    double increment  = 0.0;
    double increment1 = 1.0e-5;
    double increment3 = 1.0e-3;

    double tol = 1.0e-1;

    Vector<double> u_difference;
    Vector<double> phi_difference;

    const unsigned int n_steps        = 1000;
    const unsigned int amr_frequency  = 5;        // refine every 5 steps
    const unsigned int amr_stop_step  = 30;       // stop AMR before cracking

    std::ofstream file("force_displacement.txt");
    file << "Displacement\tForce\n";

    for (unsigned int i = 1; i <= n_steps; ++i)
    {
        // ---------------- Load increment ----------------
        if (i <= 7)
            increment += increment3;
        else
            increment += increment1;

        const double boundary_value = increment;

        std::cout << "\nLoad step " << i
                  << ", displacement = " << boundary_value << std::endl;

        // ---------------- Staggered loop ----------------
        double err = 1.0;
        unsigned int iter = 0;

        while (err > tol)
        {
            ++iter;

            // ---- Solve elasticity ----
            u_assemble_system(boundary_value);
            u_solve();
            u_new_solution = u_solution;

            // ---- Solve phase-field ----
            phi_assemble_system();
            phi_solve();
            phi_new_solution = phi_solution;

            // ---- Convergence check ----
            u_difference   = u_new_solution;
            phi_difference = phi_new_solution;

            u_difference   -= u_old_solution;
            phi_difference -= phi_old_solution;

            const double error_u =
                u_difference.l2_norm() / u_new_solution.l2_norm();
            const double error_phi =
                phi_difference.l2_norm() / phi_new_solution.l2_norm();

            err = std::max(error_u, error_phi);

            std::cout << "  iter " << iter
                      << " | error = " << err << std::endl;

            // ---- Update old solutions ----
            u_old_solution   = u_new_solution;
            phi_old_solution = phi_new_solution;
        }

        // ---------------- Accept step ----------------
        u_solution   = u_new_solution;
        phi_solution = phi_new_solution;

        calculate_force(boundary_value);
        update_qph();

        file << boundary_value << "\t" << force_data << "\n";

        output_results(
            "/home/cmml_mtech1/dealii/examples/vijaya_source/output/solution_"
            + std::to_string(i) + ".vtu");

        // ---------------- AMR (SAFE ZONE) ----------------
        if (i % amr_frequency == 0 && i <= amr_stop_step)
        {
            std::cout << ">>> Performing AMR at step " << i << std::endl;

            refine_mesh();

            // IMPORTANT: old solutions must remain consistent
            u_old_solution   = u_solution;
            phi_old_solution = phi_solution;
        }
    }

    file.close();
}
