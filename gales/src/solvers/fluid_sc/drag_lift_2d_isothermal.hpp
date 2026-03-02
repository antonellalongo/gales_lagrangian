#include <mpi.h>
#include <iostream>
#include <string>
#include <sstream>
#include <fstream>
#include <iterator>
#include <vector>


#include "../../fem/fem.hpp"
#include "../esmm/esmm.hpp"
#include "fluid.hpp"




using namespace GALES;

int drag_lift_2d(read_setup& setup)
{



  //------------------------ creating directories -----------------------------
  make_dirs("results/coeff");




  const int dim = 2;
  point<dim> dummy;


 

    

  #include "constructors.hpp"  



  // ----------------------drag lift class object-----------------------------
  f_drag_lift_isothermal<dim> drag_lift;
   
  
  std::vector<double> t_vec, C_d_vec, C_l_vec, C_d_r_vec, C_l_t_vec;

  double t = setup.pp_start_time();
  while(t < setup.pp_final_time())
  {    
    double t_iteration(MPI_Wtime());    
    print_only_pid<0>(std::cerr)<<"postprocessing at time = "<<t<<" sec.\n";

    time::get().t(t);
    fluid_io.read(setup.postprocessing_path(), "fluid_dofs/", *fluid_dof_state);     
  
    double C_d, C_l, C_d_r, C_l_t;
    drag_lift.execute(fluid_model, fluid_props, C_d, C_l, C_d_r, C_l_t);

    t_vec.push_back(t);
    C_d_vec.push_back(C_d);
    C_l_vec.push_back(C_l);
    C_d_r_vec.push_back(C_d);
    C_l_t_vec.push_back(C_l);
   
    print_only_pid<0>(std::cerr)<<"Time taken for time step = "<<MPI_Wtime()-t_iteration<<"\n"<<"\n";
    t += setup.pp_delta_t();
  }

  const double rank = get_rank();
  if(rank == 0)
  {
    std::ofstream ofile;
    ofile.open ("results/coeff/drag_lift.txt");
    for(int i=0; i<t_vec.size(); i++)
      ofile<<t_vec[i]<<"    "<<C_d_vec[i]<<"    "<<C_l_vec[i]<<"    "<<C_d_r_vec[i]<<"    "<<C_l_t_vec[i]<<std::endl;
    ofile.close();  
  }
  
  return 0;
}


int main(int argc, char* argv[])
{

  MPI_Init(&argc, &argv);
      


  //---------------- read setup file -------------------------------
  read_setup setup;
    

  if(setup.dim()==2) drag_lift_2d(setup);
  //else if(setup.dim()==3) solver<3>(setup);
      
  
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Finalize();
  return 0;
}





