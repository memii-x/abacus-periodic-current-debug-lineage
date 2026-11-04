#ifndef DRIVER_H
#define DRIVER_H

class UnitCell;

namespace ModuleRT { struct ResponseWorkerRequest; }

class Driver
{
  public:
    Driver();
    ~Driver();

    /**
     * @brief An interface function.
     * This function calls "this->reading()", "this->atomic_world()" in order.
     */
    void init();
    void check_rt_grid();
    void init_response_worker(const ModuleRT::ResponseWorkerRequest& request);

  private:
    void init_with_response_worker(const ModuleRT::ResponseWorkerRequest* request);
    /**
     * @brief Print the start information.
     *
     */
    void print_start_info();
    /**
     * @brief Reading the parameters and split the MPI world.
     * This function read the parameter in "INPUT", "STRU" etc,
     * and split the MPI world into different groups.
     */
    void reading(bool check_grid, const ModuleRT::ResponseWorkerRequest* request = nullptr);
    void initialize_unitcell(UnitCell& cell);

    /**
     * @brief An interface function.
     * This function calls "this->driver_run()" to do calculation,
     * and log the time and  memory consumed during calculation.
     */
    void atomic_world(const ModuleRT::ResponseWorkerRequest* request);

    // the actual calculations
    void driver_run(const ModuleRT::ResponseWorkerRequest* request);

    // Init harewares according to Input parameters
    void init_hardware();
    void finalize_hardware();
};

#endif
