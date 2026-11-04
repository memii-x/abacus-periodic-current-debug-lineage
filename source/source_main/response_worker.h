#ifndef ABACUS_RESPONSE_WORKER_H
#define ABACUS_RESPONSE_WORKER_H

#include <iosfwd>
#include <string>

class UnitCell;
struct Input_para;
namespace ModuleESolver { class ESolver; }
namespace ModuleRT
{
struct ResponseWorkerRequest;
std::string response_backend_id();
void print_response_capabilities(std::ostream& output);
void cleanup_response_worker(const ResponseWorkerRequest& request);
void run_response_worker(ModuleESolver::ESolver& base_solver,
                         UnitCell& cell,
                         const Input_para& input,
                         const ResponseWorkerRequest& request,
                         int world_size,
                         int world_rank);
}
#endif
