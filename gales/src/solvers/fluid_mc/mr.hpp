#include <mpi.h>
#include <iostream>
#include <string>
#include <sstream>
#include <fstream>
#include <iterator>
#include <vector>


#include "../../fem/fem.hpp"
#include "fluid.hpp"



using namespace GALES;



template<int dim>
void solver(read_setup& setup)
{
  #include "constructors.hpp"
  mass_residual<fluid_ic_bc_type, dim> m_res(fluid_ic_bc, fluid_props, fluid_model);  

  time::get().t(setup.mr_start_time());
  time::get().delta_t(setup.mr_delta_t());
  
  make_dirs(setup.postprocessing_path(), "results/mass_residual/");

  for(; time::get().t()<=setup.mr_final_time(); time::get().tick())
  {    
    double t_iteration(MPI_Wtime());    
    print_only_pid<0>(std::cerr)<<"mass residual at time = "<<time::get().t()<<" sec.\n";

    fluid_io.read(setup.postprocessing_path(), "fluid_dofs/", *fluid_dof_state, 0); 
    fluid_io.read(setup.postprocessing_path(), "fluid_dofs/", *fluid_dof_state, 1);  
    
    m_res.execute();
    std::vector<double> mr(m_res.get_mr());
    
    std::vector<int> local_gids;
    for(const auto& el: fluid_model.mesh().elements())
        local_gids.push_back(el->gid());
    
    write_mr(local_gids, mr, setup.postprocessing_path());
   
    print_only_pid<0>(std::cerr)<<"Time taken for time step = "<<MPI_Wtime()-t_iteration<<"\n"<<"\n";    
  }
}






int main(int argc, char* argv[])
{

  MPI_Init(&argc, &argv);
      


  //---------------- read setup file -------------------------------
  read_setup setup;
    

  if(setup.dim()==2) solver<2>(setup);
//  else if(setup.dim()==3) solver<3>(setup);
      
  
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
  return 0;
}
