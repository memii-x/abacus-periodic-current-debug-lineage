#include "ions_move_bfgs.h"

#include <algorithm>
#include "ions_move_basic.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"

//============= MAP OF BFGS ===========================
// (1) start() -> BFGS_Basic::check_converged()
// -> restart_bfgs() -> bfgs_routine() -> save_bfgs()
// (2) restart_bfgs -> check_move() -> reset_hessian()
// (3) bfgs_routine -> new_step() or interpolation
//============= MAP OF BFGS ===========================

Ions_Move_BFGS::Ions_Move_BFGS()
{
    // Default values for BFGS
    init_done = false;
}

Ions_Move_BFGS::~Ions_Move_BFGS(){};

void Ions_Move_BFGS::allocate()
{
    ModuleBase::TITLE("Ions_Move_BFGS", "init");
    if (init_done) 
    {
        return;
    }
    this->allocate_basic();

    // initialize data members
    // be set in save_bfgs() function.
    this->save_flag = false;
    this->init_done = true;
    return;
}

void Ions_Move_BFGS::reset()
{
    if (init_done)
    {
        std::fill(pos.begin(), pos.end(), 0.0);
        std::fill(pos_p.begin(), pos_p.end(), 0.0);
        std::fill(grad.begin(), grad.end(), 0.0);
        std::fill(grad_p.begin(), grad_p.end(), 0.0);
        std::fill(move.begin(), move.end(), 0.0);
        std::fill(move_p.begin(), move_p.end(), 0.0);

        this->reset_hessian();
    }
    this->save_flag = false;
    this->tr_min_hit = false;
    this->first_step = true;
    this->retry_gradient_ = false;

    Ions_Move_Basic::trust_radius = 0.0;
    Ions_Move_Basic::trust_radius_old = 0.0;
}

bool Ions_Move_BFGS::start(UnitCell& ucell, const ModuleBase::matrix& force, const double& energy_in, const int istep, int& update_iter, std::ofstream& ofs, std::vector<double>& etot_info, const Relax_Criteria& criteria)
{
    ModuleBase::TITLE("Ions_Move_BFGS", "start");

    if (first_step)
    {
        Ions_Move_Basic::setup_gradient(ucell, force, this->pos.data(), this->grad.data(), ofs);
        first_step = false;
    }
    else
    {
        std::vector<double> pos_tmp(3 * ucell.nat);
        Ions_Move_Basic::setup_gradient(ucell, force, pos_tmp.data(), this->grad.data(), ofs);
    }
    Ions_Move_Basic::setup_etot(energy_in, istep, etot_info);
    bool converged = Ions_Move_Basic::check_converged(ucell, this->grad.data(), update_iter, ofs, etot_info, criteria.force_thr, criteria.force_thr_ev, criteria.out_level, criteria.test_relax_method);

    const bool finite_field = static_cast<bool>(criteria.finish_trial);
    if (finite_field)
    {
        const bool accepted = converged || etot_info[0] <= etot_info[1];
        criteria.finish_trial(accepted);
        if (!converged && criteria.last_ionic_trial)
        {
            ofs << " Ionic step limit reached. Last evaluated trial accepted = " << accepted << std::endl;
            return false;
        }
    }

    if (converged)
    {
        Ions_Move_Basic::terminate(converged, update_iter, ucell, istep, ofs);
        return true;
    }
    else
    {
        this->restart_bfgs(ucell.lat0, update_iter, ofs, criteria.test_relax_method, finite_field);
        this->bfgs_routine(ucell.lat0, istep, update_iter, ofs, etot_info,
                           criteria.out_level, criteria.test_relax_method, finite_field);
        this->save_bfgs();

        Ions_Move_Basic::move_atoms(ucell, move.data(), pos.data(), ofs, criteria.test_relax_method, criteria.symmetrize_ions);
        return false;
    }
}

void Ions_Move_BFGS::restart_bfgs(const double& lat0, int& update_iter, std::ofstream& ofs,
                                  const int test_relax_method, const bool finite_field)
{
    ModuleBase::TITLE("Ions_Move_BFGS", "restart_bfgs");

    using namespace Ions_Move_Basic;

    const int dim = Ions_Move_Basic::dim;

    if (this->save_flag)
    {
        // (1) calculate the old trust radius
        trust_radius_old = 0.0;
        for (int i = 0; i < dim; i++)
        {
            // be careful! now the pos is *lat0 (Bohr)!!
            // bug(periodic boundary) trust_radius_old += (pos[i] - pos_p[i])*(pos[i] - pos_p[i]);
            trust_radius_old += this->move_p[i] * this->move_p[i];
        }
        trust_radius_old = sqrt(trust_radius_old);

        if (test_relax_method)
        {
            ModuleBase::GlobalFunc::OUT(ofs, "trust_radius_old (bohr)", trust_radius_old);
        }

        // (2)
        // normalize previous move, used in the case
        // calculate the previous movement of atoms. why I don't save it ??????????
        for (int i = 0; i < dim; i++)
        {
            // mohan add 2010-07-26.
            // there must be one of the two has the correct sign and value.
            // Finite-field Wolfe and interpolation need the work over the
            // actual step. pos is the unwrapped BFGS coordinate in bohr.
            this->move_p[i] = finite_field ? (pos[i] - pos_p[i]) / lat0
                                           : this->check_move(lat0, pos[i], pos_p[i]) / trust_radius_old;
            // std::cout << " " << std::setw(20) << move_p[i] << std::setw(20) << dpmin << std::endl;
        }
    }
    else
    {
        //    bfgs initialization
        std::fill(pos_p.begin(), pos_p.end(), 0.0);
            std::fill(grad_p.begin(), grad_p.end(), 0.0);
            std::fill(move_p.begin(), move_p.end(), 0.0);

        update_iter = 0;

        // set the trust radius old as the initial trust radius.
        trust_radius_old = relax_bfgs_init;
        this->reset_hessian();

        /*
        std::ifstream hess_file("hess_in");
        if(hess_file)
        {
            int rank1 = 0, rank2 = 0;
            hess_file >> rank1 >> rank2;
            if(rank1 == dim && rank2 == dim)
            {
                GlobalV::ofs_running << "\n Reading the approximate inverse hessian from file"<<std::endl;

                for(int i=0;i<dim;i++)
                {
                    for(int j=0;j<dim;j++)
                    {
                        hess_file >> inv_hess(i, j);
                    }
                }
            }
        }
        hess_file.close();
        */

        this->tr_min_hit = false;
    }
    return;
}

void Ions_Move_BFGS::bfgs_routine(const double lat0, const int istep, int& update_iter, std::ofstream& ofs,
                                   std::vector<double>& etot_info, const std::string& out_level,
                                   const int test_relax_method, const bool finite_field)
{
    ModuleBase::TITLE("Ions_Move_BFGS", "bfgs_routine");
    using namespace Ions_Move_Basic;

    // etot_info[0] = etot (current total energy)
    // etot_info[1] = etot_p (previous total energy)
    // ediff = etot_info[0] - etot_info[1] (computed on demand)

    if (etot_info[0] > etot_info[1])
    {
        double dE0s = 0.0;
        for (int i = 0; i < dim; i++)
        {
            dE0s += this->grad_p[i] * this->move_p[i];
        }

        double den = etot_info[0] - etot_info[1] - dE0s;

        if (den > 1.0e-16)
        {
            trust_radius = -0.5 * dE0s * trust_radius_old / den;

            if (test_relax_method)
            {
                ModuleBase::GlobalFunc::OUT(ofs, "dE0s", dE0s);
                ModuleBase::GlobalFunc::OUT(ofs, "den", den);
                ModuleBase::GlobalFunc::OUT(ofs, "interpolated trust radius", trust_radius);
            }
        }
        else if (den <= 1.0e-16)
        {
            trust_radius = 0.5 * trust_radius_old;
            ofs << " quadratic interpolation is impossible." << std::endl;
        }

        etot_info[0] = etot_info[1];
        for (int i = 0; i < dim; i++)
        {
            this->pos[i] = pos_p[i];
            this->grad[i] = grad_p[i];
        }

        if (trust_radius < relax_bfgs_rmin || (finite_field && retry_gradient_))
        {
            ofs << "trust_radius = " << trust_radius << std::endl;
            ofs << "relax_bfgs_rmin = " << relax_bfgs_rmin << std::endl;
            ofs << "relax_bfgs_rmax = " << relax_bfgs_rmax << std::endl;
            ofs << " trust_radius < relax_bfgs_rmin, reset bfgs history." << std::endl;

            if (tr_min_hit && !finite_field)
            {
                ModuleBase::WARNING_QUIT("move_ions", "trust radius is too small! Break down.");
            }

            this->reset_hessian();

            for (int i = 0; i < dim; i++)
            {
                this->move[i] = -grad[i];
            }

            if (finite_field && tr_min_hit)
            {
                // Retry from the saved geometry along its force. If that trial
                // also rises, backtrack it rather than repeating the same point.
                const double force_length = std::sqrt(dot_func(grad.data(), grad.data(), dim)) / lat0;
                const double restart_length = std::min(relax_bfgs_init, force_length);
                trust_radius = retry_gradient_ ? 0.5 * trust_radius_old : restart_length;
                retry_gradient_ = true;
                ofs << " WARNING: BFGS radius exhausted, retrying saved geometry along the force, radius (bohr) = "
                    << trust_radius << std::endl;
            }
            else
            {
                trust_radius = relax_bfgs_rmin;
            }
            tr_min_hit = true;
        }
        else if (trust_radius >= relax_bfgs_rmin)
        {
            for (int i = 0; i < dim; i++)
            {
                this->move[i] = this->move_p[i] / trust_radius_old;
            }
            tr_min_hit = false;
        }
    }
    else if (etot_info[0] <= etot_info[1])
    {
        if (finite_field)
        {
            // A successful displacement ends the previous rejection sequence.
            this->tr_min_hit = false;
            this->retry_gradient_ = false;
        }
        this->new_step(lat0, update_iter, ofs, etot_info, test_relax_method);
        if (finite_field)
        {
            // A trust radius limits the quasi-Newton move. Enlarging a small
            // step to fill the radius overshoots near a stationary geometry.
            const double move_length = std::sqrt(dot_func(move.data(), move.data(), dim));
            const double proposed = update_iter == 1 ? move_length / lat0 : move_length;
            trust_radius = std::min(trust_radius, proposed);
        }
    }

    if (out_level == "ie")
    {
        std::cout << " BFGS TRUST (Bohr)    : " << trust_radius << std::endl;
    }

    ModuleBase::GlobalFunc::OUT(ofs, "istep", istep);
    ModuleBase::GlobalFunc::OUT(ofs, "update iteration", update_iter);

    // combine the direction and move length now
    double norm = dot_func(this->move.data(), this->move.data(), dim);
    norm = sqrt(norm);

    if (norm < 1.0e-16)
    {
        ModuleBase::WARNING_QUIT("Ions_Move_BFGS", "BFGS: move-length unreasonably short");
    }
    else
    {
        // new move using trust_radius is
        // move / |move| * trust_radius (Bohr)
        for (int i = 0; i < dim; i++)
        {
            move[i] *= Ions_Move_Basic::trust_radius / norm;
        }
    }

    return;
}
