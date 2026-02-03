

//#include "stress_post_processor.h"
//#include "sed_data_post_processor.h"
//#include "vector_post_processor.h"

#include "Elasticity.h"


void Elasticity::phi_output_results(const std::string &filename) const
{
    std::cout << "output for phi is started" << std::endl;

    DataOut<2> data_out;
    data_out.attach_dof_handler(phi_dof_handler);
    data_out.add_data_vector(phi_solution, "phi_solution");
    data_out.build_patches();

    std::ofstream output(filename);
    AssertThrow(output,
                ExcMessage("Cannot open phi output file: " + filename));

    data_out.write_vtu(output);

    std::cout << "output for phi is finished" << std::endl;
}

