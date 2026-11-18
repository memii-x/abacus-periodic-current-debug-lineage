#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

#include <algorithm>
#include <cctype>
#include <array>
#include <cmath>
#include <stdexcept>

namespace ModuleIO
{
namespace
{

std::vector<int> parse_supersine_steps(const Input_Item& item, const int default_step)
{
    const std::vector<std::string> tokens
        = item.is_read() ? item.str_values : std::vector<std::string>(1, "default");
    std::vector<int> values;
    for (const std::string& token: tokens)
    {
        if (token == "default")
        {
            values.push_back(default_step);
        }
        else
        {
            std::vector<int> parsed;
            parse_expression(std::vector<std::string>(1, token), parsed);
            values.insert(values.end(), parsed.begin(), parsed.end());
        }
    }
    return values;
}

struct FieldParameterRule
{
    const char* name;
    int field_type;
    std::size_t size;
};

} // namespace

void check_td_efield_parameters(const Input_para& input)
{
    if (input.td_ttype.size() != input.td_vext_dire.size())
    {
        ModuleBase::WARNING_QUIT("ReadInput",
                                 "td_ttype and td_vext_dire must contain the same number of fields.");
    }
    if (input.td_stype < 0 || input.td_stype > 2)
    {
        ModuleBase::WARNING_QUIT("ReadInput", "td_stype must be 0, 1, or 2.");
    }
    for (const int direction: input.td_vext_dire)
    {
        if (direction < 1 || direction > 3)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_vext_dire must contain values from 1 to 3.");
        }
    }

    std::array<std::size_t, 6> field_counts = {{0, 0, 0, 0, 0, 0}};
    for (const int field_type: input.td_ttype)
    {
        if (field_type < 0 || field_type > 5)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_ttype must contain values from 0 to 5.");
        }
        ++field_counts[field_type];
    }

    const std::array<FieldParameterRule, 27> rules = {{
        {"td_erf_rate", 5, input.td_erf_rate.size()},
        {"td_erf_t0", 5, input.td_erf_t0.size()},
        {"td_erf_amp", 5, input.td_erf_amp.size()},
        {"td_gauss_freq", 0, input.td_gauss_freq.size()},
        {"td_gauss_phase", 0, input.td_gauss_phase.size()},
        {"td_gauss_sigma", 0, input.td_gauss_sigma.size()},
        {"td_gauss_t0", 0, input.td_gauss_t0.size()},
        {"td_gauss_amp", 0, input.td_gauss_amp.size()},
        {"td_trape_freq", 1, input.td_trape_freq.size()},
        {"td_trape_phase", 1, input.td_trape_phase.size()},
        {"td_trape_t1", 1, input.td_trape_t1.size()},
        {"td_trape_t2", 1, input.td_trape_t2.size()},
        {"td_trape_t3", 1, input.td_trape_t3.size()},
        {"td_trape_amp", 1, input.td_trape_amp.size()},
        {"td_trigo_freq1", 2, input.td_trigo_freq1.size()},
        {"td_trigo_freq2", 2, input.td_trigo_freq2.size()},
        {"td_trigo_phase1", 2, input.td_trigo_phase1.size()},
        {"td_trigo_phase2", 2, input.td_trigo_phase2.size()},
        {"td_trigo_amp", 2, input.td_trigo_amp.size()},
        {"td_heavi_t0", 3, input.td_heavi_t0.size()},
        {"td_heavi_amp", 3, input.td_heavi_amp.size()},
        {"td_supsine_amp", 4, input.td_supsine_amp.size()},
        {"td_supsine_freq", 4, input.td_supsine_freq.size()},
        {"td_supsine_phase", 4, input.td_supsine_phase.size()},
        {"td_supsine_sigma", 4, input.td_supsine_sigma.size()},
        {"td_supsine_tstart", 4, input.td_supsine_tstart.size()},
        {"td_supsine_tend", 4, input.td_supsine_tend.size()},
    }};
    for (const FieldParameterRule& rule: rules)
    {
        const std::size_t field_count = field_counts[rule.field_type];
        if (field_count > 0 && rule.size != field_count)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     std::string(rule.name)
                                         + " must contain exactly one value for each td_ttype "
                                         + std::to_string(rule.field_type) + " occurrence.");
        }
    }

    for (std::size_t index = 0; index < field_counts[5]; ++index)
    {
        if (!std::isfinite(input.td_erf_rate[index]) || input.td_erf_rate[index] <= 0.0
            || !std::isfinite(input.td_erf_t0[index]) || input.td_erf_t0[index] < 0.0
            || !std::isfinite(input.td_erf_amp[index]))
        {
            ModuleBase::WARNING_QUIT("ReadInput", "erf fields require finite rate > 0, t0 >= 0, and finite amp.");
        }
    }

    for (std::size_t index = 0; index < field_counts[0]; ++index)
    {
        if (input.td_gauss_sigma[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_gauss_sigma must be nonzero.");
        }
    }
    const std::array<const char*, 3> trape_step_names = {{"td_trape_t1", "td_trape_t2", "td_trape_t3"}};
    for (std::size_t index = 0; index < field_counts[1]; ++index)
    {
        const std::array<double, 3> steps = {{input.td_trape_t1[index], input.td_trape_t2[index], input.td_trape_t3[index]}};
        for (std::size_t boundary = 0; boundary < steps.size(); ++boundary)
        {
            if (steps[boundary] < 0.0 || steps[boundary] != std::floor(steps[boundary]))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         std::string(trape_step_names[boundary]) + " for trapezoid field "
                                             + std::to_string(index + 1) + " must be a nonnegative integer value.");
            }
        }
        if (input.td_trape_t1[index] > input.td_trape_t2[index]
            || input.td_trape_t2[index] > input.td_trape_t3[index])
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each trapezoid field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3.");
        }
    }
    for (std::size_t index = 0; index < field_counts[4]; ++index)
    {
        if (input.td_supsine_freq[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_supsine_freq must be nonzero.");
        }
        if (input.td_supsine_sigma[index] <= 0.0
            || input.td_supsine_sigma[index] >= ModuleBase::PI / 2.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     "td_supsine_sigma must be greater than 0 and less than pi/2.");
        }
        if (input.td_supsine_tstart[index] < input.td_tstart
            || input.td_supsine_tstart[index] >= input.td_supsine_tend[index]
            || input.td_supsine_tend[index] > input.td_tend)
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each supersine pulse must satisfy td_tstart <= td_supsine_tstart < "
                "td_supsine_tend <= td_tend.");
        }
    }
}

void ReadInput::item_rt_tddft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("lin_solver");
        item.annotation = "linear solver for real-time propagation";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Iterative linear solver used for PW real-time propagation.
* bicgstab: Biconjugate gradient stabilized (BiCGSTAB) method.
* cgs: Conjugate gradient squared (CGS) method.

The initial ground-state diagonalization is controlled by ks_solver.)";
        item.default_value = "bicgstab";
        item.unit = "";
        item.set_availability("basis_type==pw and esolver_type==tddft");
        read_sync_string(input.lin_solver);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.lin_solver != "bicgstab" && para.inp.lin_solver != "cgs")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lin_solver must be bicgstab or cgs.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("lin_precond");
        item.annotation = "right preconditioner for PW real-time propagation";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "String";
        item.description = R"(Right preconditioner used by both PW real-time linear solvers.
* kinetic: Apply the diagonal inverse $M_{\boldsymbol{G}}^{-1}=(1+\mathrm{i}\Delta t\,T_{\boldsymbol{G}}/2)^{-1}$, where $\Delta t$ is the time step in atomic units and $T_{\boldsymbol{G}}=|\boldsymbol{k}+\boldsymbol{G}+\boldsymbol{A}_{\mathrm{mid}}|^2/2$ is the kinetic energy in Hartree. In the velocity gauge, $\boldsymbol{A}_{\mathrm{mid}}=(\boldsymbol{A}_n+\boldsymbol{A}_{n+1})/2$ is the propagation vector potential in Hartree atomic units; in the length gauge, set $\boldsymbol{A}_{\mathrm{mid}}=0$.
* none: Disable preconditioning.

Preconditioning changes the convergence rate, while lin_thr still controls the residual of the original equation.)";
        item.default_value = "kinetic";
        item.unit = "";
        item.set_availability("basis_type==pw and esolver_type==tddft");
        read_sync_string(input.lin_precond);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.lin_precond != "kinetic" && para.inp.lin_precond != "none")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lin_precond must be kinetic or none.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("lin_thr");
        item.annotation = "residual tolerance of the linear solver";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Real";
        item.description = R"(Nonnegative finite residual tolerance for each band in a PW real-time linear solve $Ax=b$. A value of 0 selects $\max(10^{-10},100\epsilon)$, where $\epsilon$ is machine epsilon for the wavefunction precision (approximately $1.19209\times10^{-5}$ in single precision and $10^{-10}$ in double precision). A positive value specifies the tolerance $\tau$ directly.
* bicgstab: Require $\|b-Ax\|_2\leqslant\tau\max(1,\|b\|_2)$.
* cgs: Require $\|b-Ax\|_2\leqslant\tau\|b\|_2$ for nonzero $b$, or $\|b-Ax\|_2\leqslant\tau$ for zero $b$.

Both methods check the final residual explicitly.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==pw and esolver_type==tddft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    para.input.lin_thr = std::stod(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "lin_thr must be a nonnegative finite real number.");
        };
        sync_double(input.lin_thr);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (!std::isfinite(para.inp.lin_thr) || para.inp.lin_thr < 0.0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lin_thr must be a nonnegative finite real number.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("lin_maxiter");
        item.annotation = "maximum iterations per linear solve";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.description = "Positive maximum number of iterations for each PW real-time linear solve. Failure to converge stops the calculation. The number of self-consistency iterations is controlled separately by scf_nmax.";
        item.default_value = "500";
        item.unit = "";
        item.set_availability("basis_type==pw and esolver_type==tddft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    para.input.lin_maxiter = std::stoi(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "lin_maxiter must be a positive integer.");
        };
        sync_int(input.lin_maxiter);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.lin_maxiter <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lin_maxiter must be a positive integer.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("estep_per_md");
        item.annotation = "steps of force change";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = "The number of electronic propagation steps between two ionic steps.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.estep_per_md);
        this->add_item(item);
    }
    // real time TDDFT
    {
        Input_Item item("td_dt");
        item.annotation = "time step for evolving wavefunction";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(The time step used for electronic propagation. If td_dt is not specified, it is set to md_dt / estep_per_md. If td_dt is specified explicitly, md_dt is reset to td_dt * estep_per_md.)";
        item.default_value = "md_dt / estep_per_md";
        item.unit = "fs";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.td_dt == -1.0)
            {
                GlobalV::ofs_running << "td_dt don't exist, set td_dt with md_dt" << std::endl;
                para.input.td_dt = para.input.mdp.md_dt / para.input.estep_per_md;
            }
        };
        read_sync_double(input.td_dt);
        this->add_item(item);
    }
    {
        Input_Item item("td_edm");
        item.annotation = "the method to calculate the energy density matrix";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = R"(Method used to calculate the energy-density matrix for the overlap contribution to forces in LCAO RT-TDDFT.
* 0: Use $\mathrm{EDM}_{\boldsymbol{k}}=\frac{1}{2}\left(S_{\boldsymbol{k}}^{-1}H_{\boldsymbol{k}}\rho_{\boldsymbol{k}}+\rho_{\boldsymbol{k}}H_{\boldsymbol{k}}S_{\boldsymbol{k}}^{-1}\right)$.
* 1: Use the ground-state eigenvalue-weighted expression $\mathrm{EDM}_{\mu\nu,\boldsymbol{k}}=\sum_i w_{i\boldsymbol{k}}\epsilon_{i\boldsymbol{k}}C_{\mu i,\boldsymbol{k}}C_{\nu i,\boldsymbol{k}}^*$. This expression is deprecated for RT-TDDFT and is generally not valid when the propagated wave functions are not Hamiltonian eigenstates.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_int(input.td_edm);
        this->add_item(item);
    }
    {
        Input_Item item("td_print_eij");
        item.annotation = "print eij or not";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Real";
        item.description = R"(Controls output of the propagated-state Hamiltonian matrix elements $E_{ij}=\Braket{\psi_i | \hat{H} | \psi_j}$ to the running log. The printed band indices $i$ and $j$ are one-based global indices. Both the threshold and the printed matrix elements are in Ry.
* $\lt 0$: Disable the output.
* $\geqslant 0$: Print an element when either $\left|\operatorname{Re}E_{ij}\right|$ or $\left|\operatorname{Im}E_{ij}\right|$ is greater than or equal to td_print_eij.)";
        item.default_value = "-1";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_double(input.td_print_eij);
        this->add_item(item);
    }
    {
        Input_Item item("td_propagator");
        item.annotation = "method of propagator";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = R"(Method used to propagate the electronic states in a nonorthogonal LCAO basis. The formulas below use Hartree atomic units, with $S$, $H$, and $\Delta t=\mathtt{td\_dt}$ evaluated as required by each approximation.
* 0: Crank-Nicolson through an explicitly constructed evolution matrix, $U=\left[S+\mathrm{i}H\Delta t/2\right]^{-1}\left[S-\mathrm{i}H\Delta t/2\right]$.
* 1: Fourth-order Taylor approximation to the exponential. With $\mathcal{A}=-\mathrm{i}S^{-1}H\Delta t$, $U=I+\mathcal{A}+\mathcal{A}^2/2+\mathcal{A}^3/6+\mathcal{A}^4/24$.
* 2: Enforced time-reversal symmetry (ETRS), $U(t+\Delta t,t)=\exp\left[-\mathrm{i}S^{-1}H(t+\Delta t)\Delta t/2\right]\exp\left[-\mathrm{i}S^{-1}H(t)\Delta t/2\right]$. In the implementation, each exponential is replaced by the fourth-order Taylor polynomial from method 1 evaluated with a half time step.
* 3: Crank-Nicolson by directly solving $\left[S+\mathrm{i}H\Delta t/2\right]\psi(t+\Delta t)=\left[S-\mathrm{i}H\Delta t/2\right]\psi(t)$.

[NOTE] GPU execution currently supports only method 0 in both single-GPU and multi-GPU solver configurations. CPU execution supports methods 0 through 3.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_int(input.propagator);
        this->add_item(item);
    }
    {
        Input_Item item("td_kpoint_symmetry");
        item.annotation = "Experimental conservative static-unitary RT k-grid";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Default False preserves the existing k-grid setup. True selects spatial unitary operations preserving every configured Cartesian field direction and static atom-center sewing, without time reversal. Requires CPU LCAO RT-MD sHG (td_stype=2), nspin=1/2, kpar=bndpar=1, symmetry=1 and an MP grid. The connected trial-density and accepted force/current/Berry paths are experimental and not scientifically accepted. Runtime rejects unadapted EXX, DFT+U, DeepKS, RDMFT, DeltaSpin, stress, restart/matrix initialization and optional physical-output paths. Berry requires fully occupied leading bands with exactly empty remaining bands; changing geometry/fields must retain the selected subgroup, and an unconverged SCF cannot advance. Do not use it for production results or speed claims before matched material validation.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_kpoint_symmetry);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const auto& inp = para.inp;
            if (inp.td_kpoint_symmetry && (inp.basis_type != "lcao" || inp.esolver_type != "tddft"
                || inp.calculation != "md"
                || inp.td_stype != 2 || inp.device != "cpu" || (inp.nspin != 1 && inp.nspin != 2)
                || inp.kpar != 1 || inp.bndpar != 1 || inp.symmetry != "1"))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_kpoint_symmetry requires CPU LCAO RT-MD sHG, nspin=1/2, kpar=bndpar=1 and symmetry=1.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_orthonormalize");
        item.annotation = "Lowdin orthonormalization of the fixed occupied block";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Optional fixed-occupied-block propagation and orthonormalization. False retains all-band propagation and the original per-band normalization. True freezes the per-k strictly positive RT weights after the initial SCF is accepted: normally its occupations, or the requested ocp_set when ocp is true. Manual RT weights are applied before the first propagation, without changing the initial ground-state SCF density or its H/S history. Noncontiguous occupied columns are supported; nbands is not changed or extended. In sHG (td_stype=2), td_orthonormalize_every must be 1: every propagation trial is orthonormalized using the explicit arrival-endpoint overlap before constructing the density. Other gauges use the current Hamiltonian-frame overlap at the configured cadence. Equal positive occupations use Lowdin; unequal occupations use occupation-weighted orthonormalization. Exactly zero weights are excluded and all positive smearing tails are retained. Weights must be finite and nonnegative; negative smearing tails, including possible Methfessel-Paxton tails, are rejected. The selected RT density weights remain fixed and are not changed by orthonormalization. Changed weights or a singular occupied Gram matrix are errors. Full H/S basis blocks must be nonempty on every BLACS rank; empty selected CPU RHS blocks are supported. Distributed tensor propagation requires initialized GPU/cuBLASMp resources and nonempty local occupied RHS blocks. This switch does not by itself certify timestep accuracy, an excited-state initialization method, or restart support. With td_pt_compensation=True, the PT map always selects the frozen strictly positive block and preserves its Gram regardless of this legacy switch; the legacy Lowdin/weighted repair and cadence are not called, and unequal positive occupations are unsupported.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_orthonormalize);
        this->add_item(item);
    }
    {
        Input_Item item("td_orthonormalize_every");
        item.annotation = "Accepted electronic propagation steps between occupied-block orthonormalizations";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = R"(Orthonormalize the selected positive-occupation block on every Nth electronic propagation step, in every self-consistency trial of that step. The initial ground-state SCF and the inner iterations do not advance the electronic-step count. Default 1. When td_orthonormalize is true and td_stype is 2 (sHG), only 1 is supported: the propagator does not guarantee arrival-endpoint orthogonality on skipped steps, so larger values are rejected rather than admitting uncorrected density/force/current states. Other gauges retain selected-band propagation on intervening steps; their cadence accuracy requires separate validation.)";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_int(input.td_orthonormalize_every);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.td_orthonormalize_every <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_orthonormalize_every must be positive.");
            }
            if (para.inp.td_orthonormalize && para.inp.td_stype == 2
                && para.inp.td_orthonormalize_every != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "sHG occupied orthonormalization requires td_orthonormalize_every=1; skipped steps do not preserve the arrival-endpoint metric.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_orthonormalize_diagnostics");
        item.annotation = "Log occupied Gram defects before optional orthonormalization";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Opt-in test diagnostics written only to OUT.<suffix>/td_orthonormalization_diagnostics.tsv, not to running_md.log. On every electronic self-consistency trial and every k point with selected occupied columns, construct the selected-band Gram matrix in the arrival-endpoint overlap (sHG) or current Hamiltonian-frame overlap. Record raw pre-repair diagonal, off-diagonal, full and occupation-weighted Frobenius defects plus the k-weighted electron-count defect, including steps where orthonormalization is skipped. Applied steps also record repaired defects. Extra Gram construction and communication can be significant.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_orthonormalize_diagnostics);
        this->add_item(item);
    }
    {
        Input_Item item("td_h_closure_diagnostics");
        item.annotation = "Log successive SCF H(R) differences and supported accepted-output H closure";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Opt-in diagnostics written to OUT.<suffix>/. td_h_closure_diagnostics.tsv records successive assembled real-space H(R) differences, globally MPI-reduced reference norms and normalized residuals, with the SCF convergence flag. The first iteration of each electronic step has no preceding same-step comparison. A separate td_output_h_closure.tsv measures the accepted-output potential minus an explicit pre-propagation trial-potential snapshot using independent real-space grid integration. This second probe requires fixed-ion fixed-cell PBE/NCPP, nspin=1, td_stype=2, CPU double precision and consistently double Gint precision, kpar=bndpar=1, and no density-dependent extensions; unsupported configurations are recorded in its header without measurement. Neither diagnostic is a certified fixed-point error bound. The probe does not update SCF acceptance, production Hamiltonian caches, accepted H/S history or observables. Default-off runs do not construct the probe.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_h_closure_diagnostics);
        this->add_item(item);
    }
    {
        Input_Item item("td_endpoint_predictor");
        item.annotation = "Use the first RT endpoint density as an unmixed predictor";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = "Default-off exploratory LCAO RT-SCF option, equally available to original propagation and td_pt_evaluation=full/model. On the first SCF trial of each propagated electronic interval, use its complete computed endpoint density directly to update the potential, without mixing it with the previous endpoint density. That trial cannot satisfy SCF convergence: at least one corrector trial is mandatory. Later trials use the ordinary density mixing and unchanged convergence criteria; PT compensation retains fresh original-equation convergence, map/Gram diagnostics, full-stage and output-H checks. GS0 is unchanged. With interaction_lobatto_predict, the first density trial can use orbitals predicted from recent accepted Hamiltonians; the next trial rebuilds both physical sources. Other methods keep their usual orbital update. Requires CPU double/double-Gint LCAO RT-MD sHG, nspin=1 without SOC/noncollinearity, kpar=bndpar=1 and scf_nmax>=2, without the legacy/adaptive compensation, RT symmetry subgroup, file initial states or restart. The resolved builtin-PBE backend without EXX is checked at runtime. Actual first-stage selections are marked in running_md.log. Accuracy and cost require matched controls; this is not a material acceptance guarantee.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_endpoint_predictor);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const Input_para& inp = para.inp;
            if (!inp.td_endpoint_predictor) { return; }
            if (inp.basis_type != "lcao" || inp.esolver_type != "tddft" || inp.calculation != "md"
                || inp.device != "cpu" || inp.precision != "double" || inp.gint_precision != "double"
                || inp.nspin != 1 || inp.lspinorb || inp.noncolin || inp.td_stype != 2
                || inp.kpar != 1 || inp.bndpar != 1 || inp.scf_nmax < 2
                || inp.td_quasistatic_compensation || inp.td_compensation_adaptive || inp.td_kpoint_symmetry
                || inp.init_wfc == "file" || inp.init_vecpot_file || inp.mdp.md_restart
                || inp.mdp.md_type == "npt" || inp.mdp.md_type == "msst")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_endpoint_predictor requires the supported CPU double LCAO sHG RT-MD domain, scf_nmax>=2, and no legacy/adaptive compensation, RT subgroup, file initial states or restart.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_compensation");
        item.annotation = "Unpublished exploratory current-candidate PT compensation";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Unpublished exploratory local-derivative parallel-transport (PT) compensation for a single LCAO RT-TDDFT trajectory. Default False preserves the existing propagation and does not construct or call the new backend. True selects a joint all-k implicit-midpoint solve from the first propagation interval; it does not use the legacy accepted-history curvature or its raw startup steps. The default td_pt_evaluation=full evaluates complete current-candidate Hartree/PBE response derivatives at every provider call; model uses a frozen-source candidate-dependent model with fresh complete-stage checks before acceptance. This is not a material accuracy, stability, cost or global fourth-order guarantee.

Requires the CPU MPI/BLACS double-precision LCAO RT-MD sHG path (td_stype=2), consistently double Gint, nspin=1 without SOC/noncollinearity, kpar=bndpar=1, symmetry=-1 and an unreduced full MP k list. Resolved builtin PBE/NCPP, fixed ions/cell, actual Hamiltonian and potential components, compatible grids/layouts and the complete k list are checked at runtime. Every strictly positive RT occupation is selected and frozen, including noncontiguous columns and arbitrarily small positive values; each k must have a nonempty selected block with equal positive weights. Different k weights are allowed. Unequal positive occupations, empty k blocks and unsupported extensions reject rather than being truncated or silently approximated. Berry output requires both the GS weights and future RT weights to describe the same set of completely filled leading bands with exactly empty remaining columns at every k. Propagation of nonleading positive columns does not adapt the Berry algorithm; use berry_phase=False for such supported propagation states.

The PT map always selects the frozen strictly positive block and preserves its Gram, independently of td_orthonormalize. A True request is satisfied by that map; no additional endpoint Lowdin operation is performed. The new method does not call the legacy propagator selected by td_propagator or its td_orthonormalize_every cadence. Existing input-domain checks still apply. The new caller explicitly selects GeneralAmbient for the complete PT projection and its derivatives; it never switches policy after a failure. Raw moment Hermitian residuals remain reported diagnostics, while the physical-generator source compatibility tolerance remains 1e-10 and finite, SPD, solve, horizontal and physical-generator checks remain active. Inner success uses the fresh original endpoint equation; endpoint map and Gram defects remain diagnostics. Other affine-helper callers keep the StrictRawCompatible default. The conditional continuous-target comparison requires an initially orthonormal GS, equal positive weights within each k and a gauge-covariant density closure in the same physical frame. Per-iteration raw maxima and provider attempt/report/Strict-exceed counts are logical counts, not MPI-rank sums. Occupied-Gram diagnostics, the RT symmetry subgroup, restart, init_wfc=file and file-supplied vector potentials are unsupported. This flag is mutually exclusive with td_quasistatic_compensation and td_compensation_adaptive.

Inner acceptance requires only a fresh original endpoint-equation check. Endpoint map residuals and Gram changes are reported diagnostics; no additional endpoint orthogonalization is applied. Outer density convergence and independently measured output-H closure using td_compensation_h_closure_thr remain required. The first true midpoint uses the actually prepared arrival interval, including td_tstart=1. When td_h_closure_diagnostics is True, its separate diagnostic probe retains the existing files and adds an independent measurement; it does not decide acceptance. Failed or exhausted trials cannot advance the accepted source. No fallback to the old method or extra endpoint orthogonalization is implied. General restart_save=True is rejected because the base SCF path writes restart charge before this method can apply its independent acceptance checks. Ordinary SCF diagnostic outputs may contain unaccepted trials; only the accepted runtime source/version is protected.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_pt_compensation);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const auto& inp = para.inp;
            if (!inp.td_pt_compensation) { return; }
            if (inp.td_quasistatic_compensation || inp.td_compensation_adaptive)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation is mutually exclusive with legacy and adaptive compensation.");
            }
            if (inp.basis_type != "lcao" || inp.esolver_type != "tddft" || inp.calculation != "md"
                || inp.device != "cpu" || inp.precision != "double" || inp.gint_precision != "double"
                || inp.nspin != 1 || inp.lspinorb || inp.noncolin || inp.td_stype != 2
                || inp.kpar != 1 || inp.bndpar != 1 || inp.symmetry != "-1"
                || inp.td_orthonormalize_diagnostics || inp.td_kpoint_symmetry)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation requires CPU double/double-Gint LCAO RT-MD sHG, nspin=1 without SOC/noncollinearity, kpar=bndpar=1, symmetry=-1, and no occupied-Gram diagnostics or RT subgroup.");
            }
            if (inp.restart_save)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation does not support restart_save: restart charge would be written before independent acceptance.");
            }
            if (inp.mdp.md_restart || inp.init_wfc == "file" || inp.init_vecpot_file
                || inp.mdp.md_type == "npt" || inp.mdp.md_type == "msst")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation does not support TD restart, init_wfc=file, file vector potentials or variable-cell MD.");
            }
            if (inp.ml_exx || inp.dft_plus_u || inp.dft_plus_dmft || inp.deepks_scf || inp.imp_sol
                || inp.sc_mag_switch || inp.rdmft || !inp.vl_in_h || !inp.vh_in_h
                || !inp.xc_exch_ext.empty() || !inp.xc_corr_ext.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation requires the supported local-PBE Hamiltonian without extensions or disabled local/Hartree terms; resolved backend, full-k, geometry and occupations are checked at runtime.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_evaluation");
        item.annotation = "Time propagation method with independent endpoint checks";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "String";
        item.description = "full (default) evaluates complete current-candidate Hartree/PBE derivatives on every call. model calibrates a frozen-source approximation and audits each final outer-SCF candidate with td_pt_model_thr. Its next interval can use the last committed measured correction. single_stage evaluates the complete defect once at the self-consistent uncompensated PT predictor in each electronic interval. Its corrector updates the PBE primal and static-source curvature at every candidate and uses the predictor remainder for that interval. interaction_picture integrates the physical orbital Hamiltonian using accepted endpoint history and a self-consistent first half-step. td_pt_inner_thr bounds the orbital endpoint residual evaluated with the output density. interaction_lobatto uses a joint PBE midpoint trial and the actual endpoint SCF. Both orbital equations must close with their own densities, per k and jointly, within td_pt_inner_thr. interaction_lobatto_predict additionally requires td_endpoint_predictor=True and uses up to four accepted Hamiltonians only for the first trial of the interval. The corrector and acceptance equations are the same as interaction_lobatto. All modes require density SCF and output-H closure. Nondefault modes require td_pt_compensation=True.";
        item.default_value = "full";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if (item.str_values.size() != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_evaluation requires one propagation method.");
            }
            para.input.td_pt_evaluation = item.str_values[0];
        };
        sync_string(input.td_pt_evaluation);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const Input_para& inp = para.inp;
            if ((inp.td_pt_evaluation != "full" && inp.td_pt_evaluation != "model" && inp.td_pt_evaluation != "single_stage"
                 && inp.td_pt_evaluation != "interaction_picture" && inp.td_pt_evaluation != "interaction_lobatto"
                 && inp.td_pt_evaluation != "interaction_lobatto_predict")
                || (!inp.td_pt_compensation && inp.td_pt_evaluation != "full"))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Use full, model, single_stage, interaction_picture, interaction_lobatto or interaction_lobatto_predict. Nondefault values require td_pt_compensation.");
            }
            if (inp.td_pt_evaluation == "interaction_lobatto_predict" && !inp.td_endpoint_predictor)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "interaction_lobatto_predict requires td_endpoint_predictor.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_model_thr");
        item.annotation = "Fresh complete-stage local PT model tolerance";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Real";
        item.description = "Dimensionless local endpoint-increment tolerance for td_pt_evaluation=model: compare h times the model/complete modified-velocity difference at the same current midpoint, scaled by max(1,||Q||F), both per k and over the concatenated k list. The complete comparison includes any primal-velocity difference caused by a frozen model source. Finite and strictly between 0 and 1; default 1e-9. This is separate from td_pt_inner_thr, scf_thr and td_compensation_h_closure_thr, and is not an accumulated physical-error bound. Select using observable and model-threshold convergence. A nondefault value requires td_pt_compensation=True and td_pt_evaluation=model.";
        item.default_value = "1e-9";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true and td_pt_evaluation==model");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    const double value = std::stod(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        para.input.td_pt_model_thr = value;
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "td_pt_model_thr requires one finite real number in (0,1).");
        };
        sync_double(input.td_pt_model_thr);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const Input_para& inp = para.inp;
            const bool enabled = inp.td_pt_compensation && inp.td_pt_evaluation == "model";
            if (!std::isfinite(inp.td_pt_model_thr) || inp.td_pt_model_thr <= 0.0
                || inp.td_pt_model_thr >= 1.0 || (!enabled && inp.td_pt_model_thr != 1.0e-9))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_model_thr must be in (0,1); a changed value requires td_pt_compensation and td_pt_evaluation=model.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_model_nmax");
        item.annotation = "Maximum PT model calibration updates";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = "Maximum number of frozen-model remainder updates in one captured SCF iteration for td_pt_evaluation=model. Integer in [1,100000]; default 20. Each update requires a new constrained midpoint solve and fresh complete-stage check. Exhaustion stops without an accepted endpoint. This budget is separate from td_pt_inner_nmax and scf_nmax. A nondefault value requires td_pt_compensation=True and td_pt_evaluation=model.";
        item.default_value = "20";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true and td_pt_evaluation==model");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    const int value = std::stoi(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        para.input.td_pt_model_nmax = value;
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "td_pt_model_nmax requires one integer in [1,100000].");
        };
        sync_int(input.td_pt_model_nmax);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const Input_para& inp = para.inp;
            const bool enabled = inp.td_pt_compensation && inp.td_pt_evaluation == "model";
            if (inp.td_pt_model_nmax < 1 || inp.td_pt_model_nmax > 100000
                || (!enabled && inp.td_pt_model_nmax != 20))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_model_nmax must be in [1,100000]; a changed value requires td_pt_compensation and td_pt_evaluation=model.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_inner_nmax");
        item.annotation = "Joint PT midpoint iteration limit";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Integer";
        item.description = "Maximum number of joint PT midpoint nonlinear iterations when td_pt_compensation=True. Integer from 1 through 100000. Default 200. This limit is independent of the outer density SCF limit scf_nmax. A lower limit can be used for bounded solver diagnostics.";
        item.default_value = "200";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true");
        read_sync_int(input.td_pt_inner_nmax);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const auto& inp = para.inp;
            if (inp.td_pt_inner_nmax < 1 || inp.td_pt_inner_nmax > 100000
                || (!inp.td_pt_compensation && inp.td_pt_inner_nmax != 200))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_inner_nmax must be in [1,100000] and requires td_pt_compensation when changed from 200.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_inner_thr");
        item.annotation = "Scaled joint PT midpoint residual tolerance";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Real";
        item.description = "Dimensionless tolerance for the original PT endpoint equation residual when td_pt_compensation=True. This is the sole inner convergence criterion: both per-k and concatenated all-k scaled Frobenius equation residuals must pass after a fresh provider evaluation. Endpoint map and occupied-Gram changes are reported diagnostics, not acceptance gates. A small damped or preconditioned iterate update does not establish convergence. Finite and strictly between 0 and 1. Default 2e-14. Outer density SCF and independent output-H closure retain their separate criteria. Select the inner tolerance using observable convergence tests.";
        item.default_value = "2e-14";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    const double value = std::stod(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        para.input.td_pt_inner_thr = value;
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "td_pt_inner_thr requires one finite real number in (0,1).");
        };
        sync_double(input.td_pt_inner_thr);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const auto& inp = para.inp;
            if (!std::isfinite(inp.td_pt_inner_thr) || inp.td_pt_inner_thr <= 0.0
                || inp.td_pt_inner_thr >= 1.0
                || (!inp.td_pt_compensation && inp.td_pt_inner_thr != 2.0e-14))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_inner_thr must be in (0,1) and requires td_pt_compensation when changed from 2e-14.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_pt_repeat_check");
        item.annotation = "Check repeated initial PT provider evaluations";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = "Repeat the initial midpoint provider at the same frozen source, field, time and candidate in each inner solve. Compare the two Cayley maps and h times their velocity difference using the configured map and equation residual scales. A discrepancy above either existing inner tolerance stops before endpoint publication and reports repeat residuals. Default False. Enabled checks add one provider call per inner solve. Requires td_pt_compensation=True.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft and td_pt_compensation==true");
        read_sync_bool(input.td_pt_repeat_check);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.td_pt_repeat_check && !para.inp.td_pt_compensation)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_repeat_check requires td_pt_compensation.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_quasistatic_compensation");
        item.annotation = "Unpublished exploratory single-trajectory quasistatic compensation";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Unpublished exploratory measured-history compensation for a single LCAO RT-TDDFT trajectory. Default False preserves the existing propagation. The ordinary initial ground-state SCF seeds accepted node GS0; intervals raw1 and raw2 use the uncorrected map; active compensation starts at step3 after three accepted nodes exist. This startup does not guarantee global fourth-order accuracy. Material accuracy, stability and cost require matched validation.

The first prototype requires CPU double precision with consistently double Gint, nspin=1 without SOC/noncollinearity, calculation=md, td_stype=2, td_propagator=3, kpar=bndpar=1, and td_orthonormalize=True with td_orthonormalize_every=1. Occupied-Gram diagnostics, the RT symmetry subgroup, TD restart, init_wfc=file and file-supplied vector potentials are unsupported. Resolved PBE/NCPP, fixed ions/cell, the absence of a moving gauge and equal positive propagated occupation weights are checked at runtime; INPUT strings do not establish those conditions. Density-dependent extensions outside the local-PBE closure probe are unsupported.

Accepted-output H closure is independently measured and gated by td_compensation_h_closure_thr. That measurement is not a fixed-point error bound, and tightening scf_thr does not establish the same numerical closure threshold. Current SCF trials never become accepted history before physical convergence and independent output-H closure. A valid density-converged candidate above the output-H threshold continues the same SCF without appending history; both tolerances remain required. Invalid measurement metadata, structure, nonfinite values and exhausted SCF iterations still stop explicitly. Failures after activation stop explicitly rather than silently falling back to uncorrected propagation.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_quasistatic_compensation);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const auto& inp = para.inp;
            if (!inp.td_quasistatic_compensation) { return; }
            if (inp.td_pt_compensation)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_pt_compensation and td_quasistatic_compensation are mutually exclusive.");
            }
            if (inp.basis_type != "lcao" || inp.esolver_type != "tddft" || inp.calculation != "md"
                || inp.device != "cpu" || inp.precision != "double" || inp.gint_precision != "double"
                || inp.nspin != 1 || inp.lspinorb || inp.noncolin || inp.td_stype != 2
                || inp.propagator != 3 || inp.kpar != 1 || inp.bndpar != 1
                || !inp.td_orthonormalize || inp.td_orthonormalize_every != 1
                || inp.td_orthonormalize_diagnostics || inp.td_kpoint_symmetry)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_quasistatic_compensation requires CPU double/double-Gint LCAO RT-MD sHG, nspin=1 without SOC/noncollinearity, td_propagator=3, kpar=bndpar=1, occupied Lowdin every step, and no occupied-Gram diagnostics or RT subgroup.");
            }
            if (inp.mdp.md_restart || inp.init_wfc == "file" || inp.init_vecpot_file
                || inp.mdp.md_type == "npt" || inp.mdp.md_type == "msst")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_quasistatic_compensation does not support TD restart, init_wfc=file, file vector potentials or variable-cell MD.");
            }
            if (inp.ml_exx || inp.dft_plus_u || inp.dft_plus_dmft || inp.deepks_scf || inp.imp_sol
                || inp.sc_mag_switch || inp.rdmft || !inp.vl_in_h || !inp.vh_in_h
                || !inp.xc_exch_ext.empty() || !inp.xc_corr_ext.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_quasistatic_compensation requires the supported local-PBE Hamiltonian without density-dependent extensions or disabled local/Hartree terms; resolved PBE/NCPP and physical geometry/occupation conditions are checked at runtime.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_compensation_adaptive");
        item.annotation = "Default-off adaptive continuation for exploratory compensation";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Default-off stability continuation for td_quasistatic_compensation. When True, a failed corrected-endpoint/X closure retries the same accepted left endpoint with defect injection scales 1, 1/2, 1/4 and 1/8. Failed trials are discarded. This can preserve SCF completion while changing the finite-step trajectory; it is a stability diagnostic, not an accuracy or fourth-order guarantee. It has no effect unless td_quasistatic_compensation is True.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.td_compensation_adaptive);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.td_compensation_adaptive && !para.inp.td_quasistatic_compensation)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_compensation_adaptive requires td_quasistatic_compensation=True.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_compensation_h_closure_thr");
        item.annotation = "Independent measured output-H closure threshold for exploratory compensation";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Real";
        item.description = R"(Finite positive threshold for the independently measured accepted-output H closure used by td_quasistatic_compensation or td_pt_compensation. The numerical metric is $\|\Delta H_R\|_F/\max(1,\|H_R^{\mathrm{trial}}\|_F)$, with both Frobenius norms evaluated on the native Ry/NAO/R matrices and reduced over MPI. It is a measured residual, not a fixed-point error bound or an orthonormal-basis operator error. It is independent of the density SCF tolerance scf_thr: using the same numerical value does not prove an H error bound or authorize that value as measured closure. Default 1e-10. This unpublished exploratory parameter does not establish global fourth-order accuracy; the initial GS0/raw1/raw2 startup belongs only to td_quasistatic_compensation. The independent local-derivative td_pt_compensation path has no historical warmup and also requires material validation.)";
        item.default_value = "1e-10";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::size_t consumed = 0;
            try
            {
                if (item.str_values.size() == 1)
                {
                    const double value = std::stod(item.str_values[0], &consumed);
                    if (consumed == item.str_values[0].size())
                    {
                        para.input.td_compensation_h_closure_thr = value;
                        return;
                    }
                }
            }
            catch (const std::exception&)
            {
            }
            ModuleBase::WARNING_QUIT("ReadInput", "td_compensation_h_closure_thr must be a finite positive real number.");
        };
        sync_double(input.td_compensation_h_closure_thr);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (!std::isfinite(para.inp.td_compensation_h_closure_thr)
                || para.inp.td_compensation_h_closure_thr <= 0.0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "td_compensation_h_closure_thr must be a finite positive real number.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("td_vext");
        item.annotation = "add extern potential or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls whether a time-dependent external electric field is applied.
* True: Add a laser-material interaction (external electric field).
* False: No external electric field.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.td_vext);
        this->add_item(item);
    }
    {
        Input_Item item("td_vext_dire");
        item.annotation = "extern potential direction";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Specifies one absolute Cartesian direction for each external electric field when td_vext is enabled. Unlike the ground-state efield_dir parameter, these directions are not defined by lattice or reciprocal-lattice vectors. The number of values must equal that of td_ttype, and repeated directions are allowed; fields assigned to the same direction are added. For example, td_vext_dire 1 2 applies one field along Cartesian x and one along Cartesian y.
* 1: The external field direction is along the x-axis.
* 2: The external field direction is along the y-axis.
* 3: The external field direction is along the z-axis.)";
        item.default_value = "1";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_vext_dire);
        };
        sync_intvec(input.td_vext_dire, para.input.td_vext_dire.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_stype");
        item.annotation = "type of electric field in space domain";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Type of electric field in the space domain, i.e. the gauge of the electric field.
* 0: Length gauge, available for PW and LCAO.
* 1: Velocity gauge, available for PW and LCAO.
* 2: Hybrid gauge, available only for LCAO. See J. Chem. Theory Comput. 2025, 21, 3335-3341 for more information.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.td_stype);
        this->add_item(item);
    }
    {
        Input_Item item("td_ttype");
        item.annotation = "type of electric field in time domain";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Specifies one time-domain type for each external electric field. Its number of values must equal that of td_vext_dire. Parameters belonging to each type must provide exactly one value for every occurrence of that type, in occurrence order; fields with a repeated direction are added.

The formulas below use Hartree atomic units. For every ordinary input frequency $f$, $\omega=2\pi f$; $\Delta t=\mathtt{td\_dt}$; and $E_0$ denotes the corresponding amplitude parameter. A step-valued parameter $n_q$ represents the physical time $t_q=n_q\Delta t$.
* 0: Gaussian pulse, $E(t)=E_0\cos\left[\omega(t-t_0)+\varphi\right]\mathrm{e}^{-(t-t_0)^2/(2\sigma^2)}$, where $t_0=\mathtt{td\_gauss\_t0}\Delta t$.
* 1: Trapezoid pulse, $E(t)=E_0g(t)\cos(\omega t+\varphi)$. With $t_1=\mathtt{td\_trape\_t1}\Delta t$, $t_2=\mathtt{td\_trape\_t2}\Delta t$, and $t_3=\mathtt{td\_trape\_t3}\Delta t$, the envelope is $g(t)=t/t_1$ for $0\leqslant t\lt t_1$, $g(t)=1$ for $t_1\leqslant t\lt t_2$, $g(t)=(t_3-t)/(t_3-t_2)$ for $t_2\leqslant t\lt t_3$, and $g(t)=0$ otherwise.
* 2: Trigonometric pulse, $E(t)=E_0\cos(\omega_1t+\varphi_1)\sin^2(\omega_2t+\varphi_2)$.
* 3: Heaviside pulse defined on electronic steps. With $n_0=\mathtt{td\_heavi\_t0}$, $E(n)=E_0$ for $n\lt n_0$ and $E(n)=0$ for $n\geqslant n_0$.
* 4: Finite-support supersine pulse. For $t_{\mathrm{s}}\lt t\lt t_{\mathrm{e}}$, the envelope is $f(t)=\left\{\sin\left[\pi\frac{t-t_{\mathrm{s}}}{t_{\mathrm{e}}-t_{\mathrm{s}}}\right]\right\}^{\frac{\pi}{\sigma}\left|\frac{t-t_{\mathrm{s}}}{t_{\mathrm{e}}-t_{\mathrm{s}}}-\frac{1}{2}\right|}$ and the electric field is $E(t)=E_0\left\{f(t)\cos\left[\omega\left(t-\frac{t_{\mathrm{s}}+t_{\mathrm{e}}}{2}\right)+\varphi\right]+\frac{\dot{f}(t)}{\omega}\sin\left[\omega\left(t-\frac{t_{\mathrm{s}}+t_{\mathrm{e}}}{2}\right)+\varphi\right]\right\}$. The corresponding analytic vector potential is $\boldsymbol{A}(t)=-\frac{E_0}{\omega}f(t)\sin\left[\omega\left(t-\frac{t_{\mathrm{s}}+t_{\mathrm{e}}}{2}\right)+\varphi\right]\hat{\boldsymbol{e}}$, with $\boldsymbol{E}(t)=-\partial\boldsymbol{A}(t)/\partial t$. The envelope, electric field, and vector potential are zero at the pulse boundaries and outside the interval.

* 5: Normalized shifted-erf ramp, $E(t)=E_0[\operatorname{erfc}(r(t_0-t))/2-c]/(1-c)$, with $c=\operatorname{erfc}(rt_0)/2$, $r=\mathtt{td\_erf\_rate}$ and physical center $t_0=\mathtt{td\_erf\_t0}$ (fs, not steps). Thus $E(0)=0$ and the asymptotic plateau is $E_0=\mathtt{td\_erf\_amp}$.

In the velocity and hybrid gauges, ABACUS obtains the vector potential actually used in propagation by Simpson integration of the selected electric fields, including the supersine and erf fields, so a residual at the numerical-quadrature accuracy scale may remain.)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_ttype);
        };
        sync_intvec(input.td_ttype, para.input.td_ttype.size(), 0);
        item.check_value = [](const Input_Item&, const Parameter& para) { check_td_efield_parameters(para.inp); };
        this->add_item(item);
    }
    {
        Input_Item item("td_tstart");
        item.annotation = " number of steps where electric field starts";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(First electronic step at which the time-dependent electric field is active. The interval from td_tstart through td_tend includes both endpoints. On each active step $n$, the velocity and hybrid gauges integrate the field over $[n\Delta t,(n+1)\Delta t]$, where $\Delta t=\mathtt{td\_dt}$.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.td_tstart);
        this->add_item(item);
    }
    {
        Input_Item item("td_tend");
        item.annotation = "number of steps where electric field ends";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Last electronic step at which the time-dependent electric field is active. The interval from td_tstart through td_tend includes both endpoints. On each active step $n$, the velocity and hybrid gauges integrate the field over $[n\Delta t,(n+1)\Delta t]$, where $\Delta t=\mathtt{td\_dt}$.)";
        item.default_value = "1000";
        item.unit = "";
        read_sync_int(input.td_tend);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut1");
        item.annotation = "cut1 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Lower fractional-coordinate cutoff for the periodic spatial modulation used in the length gauge. Let $c_1=\mathtt{td\_lcut1}$, $c_2=\mathtt{td\_lcut2}$, $D=c_2-c_1$, and $G=c_1+1-c_2$. For a fractional coordinate $x$, the field factor is $\eta(x)=1$ when $c_1\leqslant x\lt c_2$ and $\eta(x)=-D/G$ elsewhere. The reversed outer interval makes the potential periodic and continuous and gives the field zero cell average.)";
        item.default_value = "0.05";
        item.unit = "";
        read_sync_double(input.td_lcut1);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut2");
        item.annotation = "cut2 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Upper fractional-coordinate cutoff for the periodic spatial modulation used in the length gauge. Let $c_1=\mathtt{td\_lcut1}$, $c_2=\mathtt{td\_lcut2}$, $D=c_2-c_1$, and $G=c_1+1-c_2$. For a fractional coordinate $x$, the field factor is $\eta(x)=1$ when $c_1\leqslant x\lt c_2$ and $\eta(x)=-D/G$ elsewhere. The reversed outer interval makes the potential periodic and continuous and gives the field zero cell average.)";
        item.default_value = "0.95";
        item.unit = "";
        read_sync_double(input.td_lcut2);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_freq");
        item.annotation = "frequency (freq) of Gauss type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Ordinary frequency $f$ in the Gaussian-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each td_ttype 0 occurrence, in occurrence order.)";
        item.default_value = "22.13";
        item.unit = "1/fs";
        item.set_availability("td_ttype contains 0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_gauss_freq);
        };
        sync_doublevec(input.td_gauss_freq, para.input.td_gauss_freq.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_phase");
        item.annotation = "phase of Gauss type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Carrier phase $\varphi$ in the Gaussian-pulse formula. Supply exactly one value for each td_ttype 0 occurrence, in occurrence order.)";
        item.default_value = "0.0";
        item.unit = "rad";
        item.set_availability("td_ttype contains 0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_gauss_phase);
        };
        sync_doublevec(input.td_gauss_phase, para.input.td_gauss_phase.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_sigma");
        item.annotation = "sigma of Gauss type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Nonzero standard deviation $\sigma$ of the Gaussian envelope. Supply exactly one value for each td_ttype 0 occurrence, in occurrence order.)";
        item.default_value = "30.0";
        item.unit = "fs";
        item.set_availability("td_ttype contains 0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_gauss_sigma);
        };
        sync_doublevec(input.td_gauss_sigma, para.input.td_gauss_sigma.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_t0");
        item.annotation = "step number of time center (t0) of Gauss type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electronic-step position of the Gaussian center, which defines $t_0=\mathtt{td\_gauss\_t0}\Delta t$. Supply exactly one value for each td_ttype 0 occurrence, in occurrence order.)";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("td_ttype contains 0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_gauss_t0);
        };
        sync_doublevec(input.td_gauss_t0, para.input.td_gauss_t0.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_amp");
        item.annotation = "amplitude of Gauss type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electric-field scale $E_0$ in the Gaussian-pulse formula. Supply exactly one value for each td_ttype 0 occurrence, in occurrence order.)";
        item.default_value = "0.25";
        item.unit = "V/Angstrom";
        item.set_availability("td_ttype contains 0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_gauss_amp);
        };
        sync_doublevec(input.td_gauss_amp, para.input.td_gauss_amp.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_freq");
        item.annotation = "frequency of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Ordinary carrier frequency $f$ in the trapezoid-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "1.60";
        item.unit = "1/fs";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_freq);
        };
        sync_doublevec(input.td_trape_freq, para.input.td_trape_freq.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_phase");
        item.annotation = "phase of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Carrier phase $\varphi$ in the trapezoid-pulse formula. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "0.0";
        item.unit = "rad";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_phase);
        };
        sync_doublevec(input.td_trape_phase, para.input.td_trape_phase.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_t1");
        item.annotation = "t1 of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electronic step defining the end of the linear rise, $t_1=\mathtt{td\_trape\_t1}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as 2.0 are accepted. Each field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "1875";
        item.unit = "";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_t1);
        };
        sync_doublevec(input.td_trape_t1, para.input.td_trape_t1.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_t2");
        item.annotation = "t2 of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electronic step defining the end of the plateau, $t_2=\mathtt{td\_trape\_t2}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as 2.0 are accepted. Each field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "5625";
        item.unit = "";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_t2);
        };
        sync_doublevec(input.td_trape_t2, para.input.td_trape_t2.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_t3");
        item.annotation = "t3 of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electronic step defining the end of the linear fall, $t_3=\mathtt{td\_trape\_t3}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as 2.0 are accepted. Each field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "7500";
        item.unit = "";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_t3);
        };
        sync_doublevec(input.td_trape_t3, para.input.td_trape_t3.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trape_amp");
        item.annotation = "amplitude of Trapezoid type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electric-field scale $E_0$ in the trapezoid-pulse formula. Supply exactly one value for each td_ttype 1 occurrence, in occurrence order.)";
        item.default_value = "2.74";
        item.unit = "V/Angstrom";
        item.set_availability("td_ttype contains 1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trape_amp);
        };
        sync_doublevec(input.td_trape_amp, para.input.td_trape_amp.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trigo_freq1");
        item.annotation = "frequency 1 of Trigonometric type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(First ordinary frequency $f_1$ in the trigonometric-pulse formula, with $\omega_1=2\pi f_1$. Supply exactly one value for each td_ttype 2 occurrence, in occurrence order.)";
        item.default_value = "1.164656";
        item.unit = "1/fs";
        item.set_availability("td_ttype contains 2");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trigo_freq1);
        };
        sync_doublevec(input.td_trigo_freq1, para.input.td_trigo_freq1.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trigo_freq2");
        item.annotation = "frequency 2 of Trigonometric type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Second ordinary frequency $f_2$ in the trigonometric-pulse formula, with $\omega_2=2\pi f_2$. Supply exactly one value for each td_ttype 2 occurrence, in occurrence order.)";
        item.default_value = "0.029116";
        item.unit = "1/fs";
        item.set_availability("td_ttype contains 2");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trigo_freq2);
        };
        sync_doublevec(input.td_trigo_freq2, para.input.td_trigo_freq2.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trigo_phase1");
        item.annotation = "phase 1 of Trigonometric type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Carrier phase $\varphi_1$ in the cosine factor of the trigonometric-pulse formula. Supply exactly one value for each td_ttype 2 occurrence, in occurrence order.)";
        item.default_value = "0.0";
        item.unit = "rad";
        item.set_availability("td_ttype contains 2");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trigo_phase1);
        };
        sync_doublevec(input.td_trigo_phase1, para.input.td_trigo_phase1.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trigo_phase2");
        item.annotation = "phase 2 of Trigonometric type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Envelope phase $\varphi_2$ in the sine-squared factor of the trigonometric-pulse formula. Supply exactly one value for each td_ttype 2 occurrence, in occurrence order.)";
        item.default_value = "0.0";
        item.unit = "rad";
        item.set_availability("td_ttype contains 2");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trigo_phase2);
        };
        sync_doublevec(input.td_trigo_phase2, para.input.td_trigo_phase2.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_trigo_amp");
        item.annotation = "amplitude of Trigonometric type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electric-field scale $E_0$ in the trigonometric-pulse formula. Supply exactly one value for each td_ttype 2 occurrence, in occurrence order.)";
        item.default_value = "2.74";
        item.unit = "V/Angstrom";
        item.set_availability("td_ttype contains 2");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_trigo_amp);
        };
        sync_doublevec(input.td_trigo_amp, para.input.td_trigo_amp.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_heavi_t0");
        item.annotation = "t0 of Heaviside type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electronic switch step $n_0$ in the Heaviside-pulse definition. The field is $E_0$ for $n\lt n_0$ and zero for $n\geqslant n_0$. Supply exactly one value for each td_ttype 3 occurrence, in occurrence order.)";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("td_ttype contains 3");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_heavi_t0);
        };
        sync_doublevec(input.td_heavi_t0, para.input.td_heavi_t0.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_heavi_amp");
        item.annotation = "amplitude of Heaviside type electric field";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electric-field scale $E_0$ in the Heaviside-pulse definition. Supply exactly one value for each td_ttype 3 occurrence, in occurrence order.)";
        item.default_value = "1.0";
        item.unit = "V/Angstrom";
        item.set_availability("td_ttype contains 3");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_heavi_amp);
        };
        sync_doublevec(input.td_heavi_amp, para.input.td_heavi_amp.size(), 0.0);
        this->add_item(item);
    }
    {
        // Aliases share canonical storage. Reject duplicate naming after all
        // tokens have been read, independently of their order in INPUT.
        const std::array<const char*, 3> names = {{"td_erf_rate", "td_erf_t0", "td_erf_amp"}};
        const std::array<const char*, 3> aliases = {{"td_error_k", "td_error_t0", "td_error_amp"}};
        const std::array<const char*, 3> units = {{"fs^-1", "fs", "V/Angstrom"}};
        const std::array<const char*, 3> defaults = {{"0.3", "5.0", "0.5"}};
        const std::array<const char*, 3> descriptions = {{
            "Positive ramp rate, not a k-point coordinate.",
            "Nonnegative physical center time in fs, never electronic steps.",
            "Signed asymptotic plateau electric field, not the unnormalized erf prefactor."}};
        typedef std::vector<double> Input_para::* FieldMember;
        const std::array<FieldMember, 3> members = {{&Input_para::td_erf_rate, &Input_para::td_erf_t0, &Input_para::td_erf_amp}};
        for (std::size_t index = 0; index < names.size(); ++index)
        {
            const std::string canonical = names[index];
            const std::string alias = aliases[index];
            const FieldMember member = members[index];
            for (int legacy = 0; legacy < 2; ++legacy)
            {
                Input_Item item(legacy ? alias : canonical);
                item.annotation = descriptions[index];
                item.category = "Real-Time TDDFT (Erf)";
                item.type = "Vector of Real";
                item.description = std::string(descriptions[index])
                    + " Supply exactly one value per td_ttype 5 occurrence, in occurrence order. "
                    + (legacy ? "Compatibility alias of " + canonical + "; do not also set the canonical name."
                              : "Compatibility alias: " + alias + "; do not set both names.");
                item.default_value = defaults[index];
                item.unit = units[index];
                item.set_availability("td_ttype contains 5");
                item.read_value = [member](const Input_Item& item, Parameter& para) {
                    parse_expression(item.str_values, para.input.*member);
                };
                if (!legacy)
                {
                    item.get_final_value = [member](Input_Item& item, const Parameter& para) {
                        for (const double value : para.inp.*member) { item.final_value << value << " "; }
                    };
                }
                else
                {
                    // OUTPUT INPUT must be reusable without containing both
                    // canonical and alias cards, which would conflict on read.
                    item.get_final_value = nullptr;
                }
                item.check_value = [this, canonical, alias](const Input_Item&, const Parameter&) {
                    bool canonical_read = false;
                    bool alias_read = false;
                    for (const auto& entry : this->get_input_lists())
                    {
                        if (entry.first == canonical) { canonical_read = entry.second.is_read(); }
                        if (entry.first == alias) { alias_read = entry.second.is_read(); }
                    }
                    if (canonical_read && alias_read)
                    {
                        ModuleBase::WARNING_QUIT("ReadInput", "Do not specify both " + canonical + " and " + alias + ".");
                    }
                };
                this->add_item(item);
            }
        }
        add_doublevec_bcast(input.td_erf_rate, para.input.td_erf_rate.size(), 0.0);
        add_doublevec_bcast(input.td_erf_t0, para.input.td_erf_t0.size(), 0.0);
        add_doublevec_bcast(input.td_erf_amp, para.input.td_erf_amp.size(), 0.0);
    }
    {
        Input_Item item("td_supsine_amp");
        item.annotation = "carrier electric-field scale of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Carrier electric-field scale $E_0$ of each supersine pulse. This is not a normalization of the complete waveform maximum, because the envelope-derivative term also contributes. Supply exactly one value for each td_ttype 4 occurrence, in occurrence order.)";
        item.default_value = "0.27";
        item.unit = "V/Angstrom";
        item.set_availability("td_ttype contains 4");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_supsine_amp);
        };
        sync_doublevec(input.td_supsine_amp, para.input.td_supsine_amp.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_freq");
        item.annotation = "carrier frequency of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Nonzero ordinary carrier frequency $f$ of each supersine pulse, with $\omega=2\pi f$. Supply exactly one value for each td_ttype 4 occurrence, in occurrence order.)";
        item.default_value = "0.18737028625";
        item.unit = "1/fs";
        item.set_availability("td_ttype contains 4");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_supsine_freq);
        };
        sync_doublevec(input.td_supsine_freq, para.input.td_supsine_freq.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_phase");
        item.annotation = "carrier phase at the center of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Electric-field carrier phase $\varphi$ at the center of each supersine envelope. A value of 0 places a cosine carrier maximum at the envelope center. Supply exactly one value for each td_ttype 4 occurrence, in occurrence order.)";
        item.default_value = "0.0";
        item.unit = "rad";
        item.set_availability("td_ttype contains 4");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_supsine_phase);
        };
        sync_doublevec(input.td_supsine_phase, para.input.td_supsine_phase.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_sigma");
        item.annotation = "shape parameter of the supersine envelope";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Real";
        item.description = R"(Dimensionless shape parameter $\sigma$ of each supersine envelope. It must satisfy $0\lt\sigma\lt\pi/2$ so that the electric field approaches zero at the pulse boundaries. Supply exactly one value for each td_ttype 4 occurrence, in occurrence order.)";
        item.default_value = "0.75";
        item.unit = "";
        item.set_availability("td_ttype contains 4");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_supsine_sigma);
        };
        sync_doublevec(input.td_supsine_sigma, para.input.td_supsine_sigma.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_tstart");
        item.annotation = "start boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the left, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{s}}=\mathtt{td\_supsine\_tstart}\Delta t$. Supply exactly one integer or default token for each td_ttype 4 occurrence, in occurrence order; each default token inherits td_tstart. The complete pulse support must lie inside the inclusive global td_tstart to td_tend interval; hard truncation of a supersine pulse is rejected.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            para.input.td_supsine_tstart = parse_supersine_steps(item, para.input.td_tstart);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tstart, para.input.td_supsine_tstart.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_tend");
        item.annotation = "end boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the right, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{e}}=\mathtt{td\_supsine\_tend}\Delta t$. Supply exactly one integer or default token for each td_ttype 4 occurrence, in occurrence order; each default token inherits td_tend. The complete pulse support must lie inside the inclusive global td_tstart to td_tend interval; hard truncation of a supersine pulse is rejected.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            para.input.td_supsine_tend = parse_supersine_steps(item, para.input.td_tend);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tend, para.input.td_supsine_tend.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("init_vecpot_file");
        item.annotation = "init vector potential through file or not";
        item.category = "Real-Time TDDFT (LCAO)";
        item.type = "Boolean";
        item.description = R"(Selects the source of the Cartesian vector potential used by LCAO RT-TDDFT.
* True: Read vector_pot.txt from the calculation working directory. Each non-comment line must contain four columns: a conventionally one-based electronic-step label followed by $A_x$, $A_y$, and $A_z$ in Hartree atomic units. These are propagation values, not endpoint samples. Rows are consumed sequentially; the first column is read as a label and is not used for lookup. If propagation continues beyond the available rows, the last row is reused.
* False: Obtain the vector potential by integrating the configured electric field.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and esolver_type==tddft");
        read_sync_bool(input.init_vecpot_file);
        this->add_item(item);
    }
    {
        Input_Item item("ocp");
        item.annotation = "change occupation or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls fixed band occupations. In PW RT-TDDFT and calculations other than LCAO RT-TDDFT, fixed values from ocp_set are applied during electronic-state setup. PW real-time propagation preserves these initial occupations. In LCAO RT-TDDFT, the initial ground-state SCF determines occupations normally; requested RT weights are applied before the first propagation and used for both column selection and density. The initial ground-state density and H/S history are retained, so this is an occupation quench, not a self-consistent excited-state preparation.
* True: Use the fixed occupations specified by ocp_set at the stage described above.
* False: Determine occupations normally; real-time propagation preserves the initial SCF occupations.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.ocp);
        this->add_item(item);
    }
    {
        Input_Item item("ocp_set");
        item.annotation = "set occupation";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "String";
        item.description = R"(Fixed finite nonnegative occupation weights used when ocp is true. Values are assigned in band order for each k-point, following k-point order. In PW RT-TDDFT and other calculations outside LCAO RT-TDDFT, this array is applied during electronic-state setup. PW propagation preserves these occupations. In LCAO RT-TDDFT, the initial ground-state SCF uses its normally determined occupations; this array is applied before the first RT propagation. Occupied columns may have intervening zero-occupation bands, but nbands must already contain every requested band. The repetition syntax N*x expands to N copies of x.
* Example: 1 10*1 0 1 expands to 13 values, with the 12th value equal to 0 and all other values equal to 1.
* After expansion, provide one block of nbands values for each k-point. If nspin is 2, provide all k-point blocks for spin up followed by all k-point blocks for spin down; otherwise, provide one block per k-point.
* The sum of all weights must equal nelec; otherwise the calculation terminates with an error.)";
        item.default_value = "None";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            try
            {
                parse_expression(item.str_values, para.input.ocp_kb);
            }
            catch (const std::exception& exception)
            {
                const std::string message = "Invalid ocp_set: " + std::string(exception.what());
                ModuleBase::WARNING_QUIT("ReadInput", message);
            }
        };
        item.check_value = [](const Input_Item&, const Parameter& para) {
            if (para.inp.ocp)
            {
                for (const double weight : para.inp.ocp_kb)
                {
                    if (!std::isfinite(weight) || weight < 0.0)
                    {
                        ModuleBase::WARNING_QUIT("ReadInput", "ocp_set weights must be finite and nonnegative");
                    }
                }
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if(item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_doublevec_bcast(input.ocp_kb, para.input.ocp_kb.size(), 0.0);
        this->add_item(item);
    }
}
void ReadInput::item_tdofdft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // TD-OFDFT
    {
        Input_Item item("of_cd");
        item.annotation = "add CD Potential or not";
        item.category = "TDOFDFT: time dependent orbital free density functional theory";
        item.type = "Boolean";
        item.description = R"(Added the current dependent(CD) potential. (https://doi.org/10.1103/PhysRevB.98.144302)
* True: Added the CD potential.
* False: Not added the CD potential.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tdofdft");
        read_sync_bool(input.of_cd);
        this->add_item(item);
    }
    {
        Input_Item item("of_mcd_alpha");
        item.annotation = "parameter of modified CD Potential";
        item.category = "TDOFDFT: time dependent orbital free density functional theory";
        item.type = "Real";
        item.description = "The value of the parameter alpha in modified CD potential method. mCDPotential=alpha*CDPotential (proposed in paper PhysRevB.98.144302)";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==tdofdft");
        read_sync_double(input.of_mCD_alpha);
        this->add_item(item);
    }
}
void ReadInput::item_lr_tddft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("xc_kernel");
        item.annotation = "exchange correlation (XC) kernel for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = "The exchange-correlation kernel used in the calculation. Currently supported: RPA, LDA, PBE, HSE, HF.";
        item.default_value = "LDA";
        item.unit = "";
        read_sync_string(input.xc_kernel);
        this->add_item(item);
    }
    {
        Input_Item item("lr_init_xc_kernel");
        item.annotation = "The method to initalize the xc kernel";
        item.category = "Linear Response TDDFT";
        item.type = "Vector of String (>=1 values)";
        item.description = R"(The method to initalize the xc kernel.
* "default": Calculate xc kernel from the ground-state charge density.
* "file": Read the xc kernel on grid from the provided files. The following words should be the paths of ".cube" files, where the first 1 (nspin==1) or 3 (nspin==2, namely spin-aa, spin-ab and spin-bb) will be read in. The parameter xc_kernel will be invalid. Now only LDA-type kernel is supported as the potential will be calculated by directly multiplying the transition density.
* "from_charge_file": Calculate fxc from the charge density read from the provided files. The following words should be the paths of ".cube" files, where the first nspin files will be read in.)";
        item.default_value = "\"default\"";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            auto& ifxc = para.input.lr_init_xc_kernel;
            for (int i = 0; i < count; i++) { ifxc.push_back(item.str_values[i]); }
            };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.lr_init_xc_kernel.empty()) { para.input.lr_init_xc_kernel.push_back("default"); }
            };
        sync_stringvec(input.lr_init_xc_kernel, para.input.lr_init_xc_kernel.size(), "default");
        this->add_item(item);
    }
    {
        Input_Item item("lr_solver");
        item.annotation = "the eigensolver for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = R"(The method to solve the Casida equation in LR-TDDFT under Tamm-Dancoff approximation (TDA).
* dav/dav_subspace/cg: Construct and diagonalize the Hamiltonian matrix iteratively with Davidson/Non-ortho-Davidson/CG algorithm.
* lapack: Construct the full matrix and directly diagonalize with LAPACK.
* spectrum: Calculate absorption spectrum only without solving Casida equation.)";
        item.default_value = "dav";
        item.unit = "";
        read_sync_string(input.lr_solver);
        this->add_item(item);
    }
    {
        Input_Item item("lr_thr");
        item.annotation = "convergence threshold of the LR-TDDFT eigensolver";
        item.category = "Linear Response TDDFT";
        item.type = "Real";
        item.description = "The convergence threshold of iterative diagonalization solver for LR-TDDFT. It is a pure-math number with the same meaning as pw_diag_thr, but since the Casida equation is a one-shot eigenvalue problem, it is also the convergence threshold of LR-TDDFT.";
        item.default_value = "1e-2";
        item.unit = "";
        read_sync_double(input.lr_thr);
        this->add_item(item);
    }
    {
        Input_Item item("nocc");
        item.annotation = "the number of occupied orbitals to form the 2-particle basis ( <= nelec/2)";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = R"(The number of occupied orbitals (up to HOMO) used in the LR-TDDFT calculation.
* Note: If the value is illegal ( > nelec/2 or <= 0), it will be autoset to nelec/2.)";
        item.default_value = "nband";
        item.unit = "";
        read_sync_int(input.nocc);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            const int nocc_default = std::max(static_cast<int>(para.input.nelec + 1) / 2, para.input.nbands);
            if (para.input.nocc <= 0 || para.input.nocc > nocc_default) { para.input.nocc = nocc_default; }
            };
        this->add_item(item);
    }
    {
        Input_Item item("nvirt");
        item.annotation = "the number of virtual orbitals to form the 2-particle basis (nocc + nvirt <= nbands)";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = "The number of virtual orbitals (starting from LUMO) used in the LR-TDDFT calculation.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.nvirt);
        this->add_item(item);
    }
    // Linear Responce TDDFT
    {
        Input_Item item("lr_nstates");
        item.annotation = "the number of 2-particle states to be solved";
        item.category = "Linear Response TDDFT";
        item.type = "Integer";
        item.description = "The number of 2-particle states to be solved.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.lr_nstates);
        this->add_item(item);
    }
    {
        Input_Item item("lr_unrestricted");
        item.annotation = "Whether to use unrestricted construction for LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "Boolean";
        item.description = R"(Whether to use unrestricted construction for LR-TDDFT (the matrix size will be doubled).
* True: Always use unrestricted LR-TDDFT.
* False: Use unrestricted LR-TDDFT only when the system is open-shell.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.lr_unrestricted);
        this->add_item(item);
    }
    {
        Input_Item item("abs_wavelen_range");
        item.annotation = "the range of wavelength(nm) to output the absorption spectrum ";
        item.category = "Linear Response TDDFT";
        item.type = "Real Real";
        item.description = "The range of the wavelength for the absorption spectrum calculation.";
        item.default_value = "0.0 0.0";
        item.unit = "nm";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.abs_wavelen_range.push_back(std::stod(item.str_values[i]));
            }
            };
        sync_doublevec(input.abs_wavelen_range, 2, 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_lr");
        item.annotation = "whether to output the eigenvectors (excitation amplitudes) in the particle-hole basis";
        item.category = "Linear Response TDDFT";
        item.type = "Boolean";
        item.description = "Whether to output the eigenstates (excitation energy) and eigenvectors (excitation amplitude) of the LR-TDDFT calculation. The output files are OUT.{suffix}/Excitation_Amplitude_${processor_rank}.dat.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_wfc_lr);
        this->add_item(item);
    }
    {
        Input_Item item("abs_gauge");
        item.annotation = "whether to use length or velocity gauge to calculate the absorption spectrum in LR-TDDFT";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = "Whether to use length or velocity gauge to calculate the absorption spectrum in LR-TDDFT.";
        item.default_value = "velocity";
        item.unit = "";
        read_sync_string(input.abs_gauge);
        this->add_item(item);
    }
    {
        Input_Item item("abs_broadening");
        item.annotation = "the broadening (eta) for LR-TDDFT absorption spectrum";
        item.category = "Linear Response TDDFT";
        item.type = "Real";
        item.description = "The broadening factor for the absorption spectrum calculation.";
        item.default_value = "0.01";
        item.unit = "";
        read_sync_double(input.abs_broadening);
        this->add_item(item);
    }
}
}
