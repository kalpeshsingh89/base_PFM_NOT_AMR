

#include "stress_post_processor.h"
#include "strain_post_processor.h"
#include "sed_data_post_processor.h"
#include "vector_post_processor.h"

#include "Elasticity.h"


void Elasticity::output_results(const std::string &filename) const
{

    StressPostProcessor stress_tensor;
    StrainPostProcessor strain_tensor;
    SEDDataPostProcessor sed_data_post_processor;
    VectorPostProcessor solution1;

    Vector<double> cell_id_averaged(triangulation.n_active_cells());
    // ///Calculate the strain energy density average per cell and print out
    // for (auto &cell: triangulation.active_cell_iterators())
    // {
    //     double sed = 0;
    //     for (unsigned int q = 0;q<quadrature_formula.size();++q)
    //         sed+= reinterpret_cast<history*>(cell->user_pointer())[q].history_variable;
    //
    //     cell_id_averaged(cell->active_cell_index()) = sed/quadrature_formula.size();
    // }


   // std::cout << "output  for u is started" << std::endl;

    DataOut<2> data_out;

    data_out.attach_dof_handler(dof_handler);

    data_out.add_data_vector(cell_id_averaged,"Averaged_strain_energy_density");

    std::vector<DataComponentInterpretation::DataComponentInterpretation>
            interpretation (2,DataComponentInterpretation::component_is_part_of_vector);

    std::vector<std::string> u_solution_names;
    u_solution_names.emplace_back("x_displacement");
    u_solution_names.emplace_back("y_displacement");

    data_out.add_data_vector(dof_handler, u_solution, u_solution_names, interpretation); //For outputting the u_solution

    data_out.add_data_vector(phi_dof_handler, phi_solution, "PhaseField");

    data_out.add_data_vector(u_solution,stress_tensor);
    data_out.add_data_vector(u_solution,strain_tensor);
    data_out.add_data_vector(u_solution,sed_data_post_processor);
    data_out.add_data_vector(u_solution,solution1);

    data_out.build_patches();
    std::ofstream output(filename);
    data_out.write_vtu(output);

   // std::cout << "output  for u is finished" << std::endl;
}

