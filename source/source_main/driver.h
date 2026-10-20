#ifndef DRIVER_H
#define DRIVER_H

class UnitCell;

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

  private:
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
    void reading(bool check_grid);
    void initialize_unitcell(UnitCell& cell);

    /**
     * @brief An interface function.
     * This function calls "this->driver_run()" to do calculation,
     * and log the time and  memory consumed during calculation.
     */
    void atomic_world();

    // the actual calculations
    void driver_run();

    // Init harewares according to Input parameters
    void init_hardware();
    void finalize_hardware();
};

#endif
