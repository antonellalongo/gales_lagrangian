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
  fluid_properties fluid_props;  
  
  const int nb_comp = fluid_props.nb_comp();
  int nb_dofs_f = 2 + dim + nb_comp - 1;  
  if(setup.isothermal())   nb_dofs_f = 1+dim + nb_comp - 1;
  
  Mesh<dim> mesh(setup.fluid_mesh_file(), nb_dofs_f, setup, "serial");
  const int n_population = 100;
  read_geom g;   

  time::get().t(setup.pp_start_time());
  time::get().delta_t(setup.pp_delta_t());
  
  lagrangian<dim> lagr(fluid_props, setup, mesh, n_population, g); 
    
  for(; time::get().t()<=setup.pp_final_time(); time::get().tick())
  {    
    double t_iteration(MPI_Wtime());    
    print_only_pid<0>(std::cerr)<<"postprocessing at time = "<<time::get().t()<<" sec.\n";
    
    std::string s = double_to_string_trim(time::get().t(), 2);
    std::string path = setup.postprocessing_path() + "/results/fluid_dofs/fluid_dofs_" + s;
    std::vector<double> dofs = read_binary_double_column(path);    

    lagr.execute(dofs);
    lagr.execute(dofs, fluid_props);
   
    print_only_pid<0>(std::cerr)<<"Time taken for time step = "<<MPI_Wtime()-t_iteration<<"\n"<<"\n";    
  }

}






int main(int argc, char* argv[])
{

  MPI_Init(&argc, &argv);

  //---------------- read setup file -------------------------------
  read_setup setup; 

  if(setup.dim()==2) solver<2>(setup);
  //else if(setup.dim()==3) solver<3>(setup);
        
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
  return 0;
}
