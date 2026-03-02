#ifndef FLUID_ASSEMBLY_HPP_
#define FLUID_ASSEMBLY_HPP_


#include "../../fem/fem.hpp"



namespace GALES {





  template<typename integral_type, typename integral_td_type, typename dofs_ic_bc_type, int dim>
  class fluid_assembly
  {
      using model_type = model<dim>;
      using vec = boost::numeric::ublas::vector<double>;
      using mat = boost::numeric::ublas::matrix<double>;

    public:


     // This is for Euler-backward method
    double execute(integral_type& integral, integral_td_type& integral_td, dofs_ic_bc_type& dofs_ic_bc, model_type& f_model, linear_system& lp)
    {
      double start(MPI_Wtime());      
      
      std::vector<vec> dofs_fluid(f_model.state().num_slot());

      lp.clear();
      for(const auto& el: f_model.mesh().elements())
      {
	f_model.extract_element_dofs(el->lid(), dofs_fluid);

        const int nb_dofs = dofs_fluid[0].size();
        vec r(nb_dofs, 0.0);
        mat m(nb_dofs, nb_dofs, 0.0);

	integral.execute(*el, dofs_fluid, m, r);
	integral_td.execute(*el, dofs_fluid, m, r);
	lp.assemble(el->dofs_gids(), el->dofs_constraints(dofs_ic_bc), m, r);
      }
      lp.assembled();       
      return MPI_Wtime()-start;                  
    }
    
    




     // This is for Euler-backward method with moving mesh
    double execute(integral_type& integral, dofs_ic_bc_type& dofs_ic_bc, model_type& f_model, model_type& e_model, linear_system& lp)
    {
      double start(MPI_Wtime());      
      
      std::vector<vec> dofs_fluid(f_model.state().num_slot());
      std::vector<vec> dofs_elastostatic(e_model.state().num_slot());

      lp.clear();
      for(const auto& el: f_model.mesh().elements())
      {
	f_model.extract_element_dofs(el->lid(), dofs_fluid);
	e_model.extract_element_dofs(el->lid(), dofs_elastostatic);

        const int nb_dofs = dofs_fluid[0].size();
        vec r(nb_dofs, 0.0);
        mat m(nb_dofs, nb_dofs, 0.0);

	integral.execute(*el, dofs_elastostatic, dofs_fluid, m, r);
	lp.assemble(el->dofs_gids(), el->dofs_constraints(dofs_ic_bc), m, r);
      }
//      lp.assembled();       
      return MPI_Wtime()-start;                  
    }






     // This is for Generalized-alpha method 
    double execute(integral_type& integral, dofs_ic_bc_type& dofs_ic_bc, model_type& f_model, linear_system& lp, model_type& f_dot_model)
    {
      double start(MPI_Wtime());      
      
      std::vector<vec> dofs_fluid(f_model.state().num_slot());
      std::vector<vec> dofs_fluid_dot(f_dot_model.state().num_slot());

      lp.clear();
      for(const auto& el: f_model.mesh().elements())
      {
        f_model.extract_element_dofs(el->lid(), dofs_fluid);
        f_dot_model.extract_element_dofs(el->lid(), dofs_fluid_dot);

        const int nb_dofs = dofs_fluid[0].size();
        vec r(nb_dofs, 0.0);
        mat m(nb_dofs, nb_dofs, 0.0);

        integral.execute(*el, dofs_fluid, m, r, dofs_fluid_dot);
        lp.assemble(el->dofs_gids(), el->dofs_constraints(dofs_ic_bc), m, r);
      }
//      lp.assembled();       
      return MPI_Wtime()-start;                  
    }
    
    




     // This is for Generalized-alpha method with moving mesh
    double execute(integral_type& integral, dofs_ic_bc_type& dofs_ic_bc, model_type& f_model, model_type& e_model, linear_system& lp, model_type& f_dot_model)
    {
      double start(MPI_Wtime());      
      
      std::vector<vec> dofs_fluid(f_model.state().num_slot());
      std::vector<vec> dofs_fluid_dot(f_dot_model.state().num_slot());
      std::vector<vec> dofs_elastostatic(e_model.state().num_slot());

      lp.clear();
      for(const auto& el: f_model.mesh().elements())
      {
        f_model.extract_element_dofs(el->lid(), dofs_fluid);
        f_dot_model.extract_element_dofs(el->lid(), dofs_fluid_dot);
        e_model.extract_element_dofs(el->lid(), dofs_elastostatic);

        const int nb_dofs = dofs_fluid[0].size();
        vec r(nb_dofs, 0.0);
        mat m(nb_dofs, nb_dofs, 0.0);

        integral.execute(*el, dofs_elastostatic, dofs_fluid, m, r, dofs_fluid_dot);
        lp.assemble(el->dofs_gids(), el->dofs_constraints(dofs_ic_bc), m, r);
      }
//      lp.assembled();       
      return MPI_Wtime()-start;                  
    }

    
  
  };



}//namespace GALES
#endif
