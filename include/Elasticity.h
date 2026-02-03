#ifndef __ELASTICITY_H_INCLUDED__
#define __ELASTICITY_H_INCLUDED__

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function.h>
#include <deal.II/base/symmetric_tensor.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_refinement.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/affine_constraints.h>

#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>
#include <deal.II/numerics/solution_transfer.h>

#include <fstream>

using namespace dealii;

class Elasticity
{
public:
    Elasticity();
    void run();

private:
    /* ---------- Material parameters ---------- */
    double lambda, mu, Gc, lo, k;

    /* ---------- Mesh ---------- */
    Triangulation<2> triangulation;

    /* ---------- DoFs ---------- */
    DoFHandler<2> dof_handler;
    DoFHandler<2> phi_dof_handler;

    FESystem<2> fe;      // displacement
    FE_Q<2>     phi_fe; // phase field

    QGauss<2> quadrature;
    const unsigned int top_boundary_id = 2;

    /* ---------- Constraints ---------- */
    AffineConstraints<double> u_constraints;
    AffineConstraints<double> phi_constraints;

    /* ---------- Linear systems ---------- */
    SparseMatrix<double> u_matrix;
    Vector<double>       u_rhs, u, u_old;

    SparseMatrix<double> phi_matrix;
    Vector<double>       phi_rhs, phi, phi_old;

    /* ---------- AMR ---------- */
    Vector<float>  estimated_error;
    Vector<double> cell_history_H;

    /* ---------- Quadrature history ---------- */
    struct QPData : public TransferableQuadraturePointData
    {
        double H = 0.0;

        unsigned int number_of_values() const override { return 1; }

        void pack_values(std::vector<double> &v) const override
        { v[0] = H; }

        void unpack_values(const std::vector<double> &v) override
        { H = v[0]; }
    };

    CellDataStorage<typename Triangulation<2>::cell_iterator, QPData>
        qph;

    /* ---------- Core functions ---------- */
    void make_grid();
    void setup_system();
    void setup_system_after_refinement();

    void u_assemble(double disp);
    void u_solve();

    void phi_assemble();
    void phi_solve();

    double H_plus(const SymmetricTensor<2,2> &eps);

    /* ---------- AMR + history ---------- */
    void estimate_error_phi();
    void compress_history();
    void restore_history();
    void refine_mesh();

    /* ---------- Output ---------- */
    void output(unsigned int step) const;
};

#endif

