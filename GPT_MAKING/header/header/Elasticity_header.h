#ifndef __MAIN_ALL_HEADER_H_INCLUDED__
#define __MAIN_ALL_HEADER_H_INCLUDED__

#include "allheaders.h"

// struct history
// {
//     double history_variable;
//     int number;
// };


class Elasticity
{
public:
    Elasticity();

    void run();
    void refine_mesh();
   // double E, nu;
    double lambda, mu; // making these variables as public. (these are accessible outside (for example in the main function) and inside class)
    double Gc;
    double lo;
    double k;


private:
    void make_grid();
    void setup_system();
    void u_assemble_system(double boundary_value);
    void phi_assemble_system();
    void u_solve();
    void phi_solve();
    const unsigned int top_boundary_id;
    void output_results(const std::string &filename) const;
    double H_plus(const SymmetricTensor<2,2> &strain);
    void set_up_qph();
    void update_qph();
    void constraints_phi();

    void calculate_force(double displacement);

    Triangulation<2> triangulation;
    DoFHandler<2>    dof_handler;
    DoFHandler<2>    phi_dof_handler;
    FESystem<2>    fe;
    FESystem<2>    phi_fe;

// Now, we define the vector of size history (struct name)  by a name quadrature_point_history

    const QGauss<2> quadrature_formula;

    // std::vector<history> quadrature_point_history;

    SparsityPattern      sparsity_pattern, phi_sparsity_pattern;


// For solving displacement

    SparseMatrix<double> u_system_matrix;
    Vector<double> u_solution;
    Vector<double> u_system_rhs;
    Vector<double> u_new_solution;
    Vector<double> u_old_solution;


// For solving phi

    SparseMatrix<double> phi_system_matrix;
    Vector<double> phi_solution;
    Vector<double> phi_system_rhs;
    Vector<double> phi_new_solution;
    Vector<double> phi_old_solution;
    Vector<double> projected_phi;

// For Calculating Force vs displacement file

    double applied_displacement;
    double force_data;


// we are declaring 2 vector (vertical array) whose elements are ux and uy respectively

    Vector<double> ux_disp; // ux displacement
    Vector<double> uy_disp; // uy displacement

// ****** Cell Data Storage for history variable ********
    class Q_Data : public TransferableQuadraturePointData
    {
    public:
        Q_Data() = default;
        virtual ~Q_Data() = default;

        // Number of scalar values to pack/unpack
        unsigned int number_of_values() const override
        {
            return 2;  // Only store value_H, value_H_new, and phi_at_gauss
        }

        // Pack data into vector
        void pack_values(std::vector<double> &scalars) const override
        {
            Assert(scalars.size() == 2, ExcInternalError());
            scalars[0] = value_H;
            scalars[1] = value_H_new;
            //scalars[2] = phi_at_gauss;
        }

        // Unpack data from vector
        void unpack_values(const std::vector<double> &scalars) override
        {
            Assert(scalars.size() == 2, ExcInternalError());
            value_H        = scalars[0];
            value_H_new    = scalars[1];
        //    phi_at_gauss   = scalars[2];
        }

        double value_H;        // stored (history) value
        double value_H_new;    // new candidate value
       // double phi_at_gauss;  // phi value at Gauss point
    };

    CellDataStorage<Triangulation<2>::cell_iterator, Q_Data>
      quadrature_point_history_field;




};


#endif //__MAIN_ALL_HEADER_H_INCLUDED__
