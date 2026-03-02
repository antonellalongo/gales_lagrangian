#ifndef _MASS_RESIDUAL_2D_HPP_
#define _MASS_RESIDUAL_2D_HPP_



#include "../../fem/fem.hpp"




namespace GALES
{



  template<typename ic_bc_type, int dim>
  class mass_residual{};

    



  template<typename ic_bc_type>
  class mass_residual<ic_bc_type, 2>
  {
    using element_type = element<2>;
    using vec = boost::numeric::ublas::vector<double>;
    using mat = boost::numeric::ublas::matrix<double>;

    public :

    mass_residual(ic_bc_type& ic_bc, fluid_properties& props, model<2>& model)
    :
    nb_dof_fluid_(model.mesh().nb_nd_dofs()),
    nb_comp_(props.nb_comp()),

    f_model(model),

    ic_bc_(ic_bc),
    props_(props),
    setup_(model.setup()),

    JNxW_(2,0.0),
    JxW_(0.0),
    dt_(0.0),

    P_(nb_dof_fluid_,0.0),
    I_(nb_dof_fluid_,0.0),
    
    Y_(nb_comp_,0.0),
    
    rho_p_(0.0),
    rho_(0.0),

    tol_(std::numeric_limits<double>::epsilon()),
    
    mr_(f_model.mesh().elements().size(),0.0)
    {}



     void assign(const vec &v, double &p, double &vx, double &vy, double &T, vec &Y)
     {
        p =  v[0];        vx = v[1];        vy = v[2];        T =  v[3];

        for(int i=0; i<nb_comp_-1;i++)
          Y[i] = v[4+i];
        Y[nb_comp_-1] = 1.0 - std::accumulate(&Y[0], &Y[nb_comp_-1], 0.0);
     }



     void assign(const vec &v, double &p, double &vx, double &vy, vec &Y)
     {
        p =  v[0];        vx = v[1];        vy = v[2];       

        for(int i=0; i<nb_comp_-1;i++)
          Y[i] = v[3+i];
        Y[nb_comp_-1] = 1.0 - std::accumulate(&Y[0], &Y[nb_comp_-1], 0.0);
     }




     void get_dofs(const std::vector<vec>& dofs_fluid)
     {
         dt_= time::get().delta_t();
 
         P_orig_fluid_ = dofs_fluid[1];
         I_orig_fluid_ = dofs_fluid[0];
     }
 



 
     void get_properties_vars()
     {
         if(setup_.isothermal())
         {
              double p,vx,vy;
              vec Y(nb_comp_);
              assign(P_,p,vx,vy,Y);
              props_.properties(p, Y, 0.0);
              rho_p_ = props_.rho();
         }
         else
         {
              double p,vx,vy,T;
              vec Y(nb_comp_);
              assign(P_,p,vx,vy,T,Y);
              props_.properties(p, T, Y, 0.0);
              rho_p_ = props_.rho();
         }
         if(setup_.isothermal())
         {
              assign(I_,p_,vx_,vy_,Y_);
              props_.properties(p_, Y_, 0.0);
              rho_ = props_.rho();
         }
         else
         {
             assign(I_,p_,vx_,vy_,T_,Y_);
             props_.properties(p_, T_, Y_, 0.0);
             rho_ = props_.rho();
         }  
     }
 




     void interpolation()
     {
          quad_ptr_->interpolate(I_orig_fluid_,I_);         
          quad_ptr_->interpolate(P_orig_fluid_,P_);    
     }
 

     void set_el_data_size()
     {    
         P_orig_fluid_.resize(nb_dof_fluid_*nb_el_nodes_, false);
         I_orig_fluid_.resize(nb_dof_fluid_*nb_el_nodes_, false);         
         sum_ = 0.0;
     }


     void execute()
     {
         std::vector<vec> dofs_fluid(f_model.state().num_slot());
     
         for(const auto& el: f_model.mesh().elements())
         {
	     f_model.extract_element_dofs(el->lid(), dofs_fluid);
        
             const int nb_dofs = dofs_fluid[0].size();

	     execute(*el, dofs_fluid);
         }
     }


     void execute(const element_type& el, const std::vector<vec>& dofs_fluid)
     {
         nb_el_nodes_ = el.nb_nodes();      
         set_el_data_size();

         get_dofs(dofs_fluid);

         for(const auto& quad_ptr : el.quad_i())
         {
              quad_ptr_ = quad_ptr;
              JxW_ = quad_ptr_->JxW();   
              interpolation();
              get_properties_vars();
              RM_i();
         }

         for(int i=0; i<el.nb_sides(); i++)
         {
              if(el.is_side_on_boundary(i))
              {
                    auto bd_nodes = el.side_nodes(i);
                    auto side_flag = el.side_flag(i);
                
                    for(const auto& quad_ptr: el.quad_b(i))
                    {
                        quad_ptr_ = quad_ptr;               
                        JNxW_ = quad_ptr_->JNxW();      
                        interpolation();
                        get_properties_vars();             
                        RM_b(bd_nodes, side_flag);
                   }
              }
              else
              {          
                    for(const auto& quad_ptr: el.quad_b(i))
                    {
                       quad_ptr_ = quad_ptr;               
                       JNxW_ = quad_ptr_->JNxW();  
                       interpolation();
                       get_properties_vars();
                       RM_b();
                    }
             }  
         }          
         mr_[el.lid()] = sum_;
     }
 
 
     void RM_i()
     {    
         for (int b=0; b<nb_el_nodes_; b++)
         {
             sum_ += quad_ptr_->sh(b)*(rho_-rho_p_)/dt_*JxW_;
             sum_ -= quad_ptr_->dsh_dx(b)*rho_*vx_*JxW_;
             sum_ -= quad_ptr_->dsh_dy(b)*rho_*vy_*JxW_;
         }        
     }


     void RM_b()
     {
         for(int b=0;b<nb_el_nodes_;b++)
         {
             sum_ += quad_ptr_->sh(b)*rho_*vx_*JNxW_[0];
             sum_ += quad_ptr_->sh(b)*rho_*vy_*JNxW_[1];
         }
     }

     void RM_b(std::vector<int>& bd_nodes, int side_flag)
     {
         double mass_flux1, mass_flux2;
         if(ic_bc_.mass_flux1(bd_nodes, side_flag).first)
               mass_flux1 = ic_bc_.mass_flux1(bd_nodes, side_flag).second;
         else mass_flux1 = rho_*vx_;
         if(ic_bc_.mass_flux2(bd_nodes, side_flag).first)
               mass_flux2 = ic_bc_.mass_flux2(bd_nodes, side_flag).second;
         else mass_flux2 = rho_*vy_;

         for(int b=0;b<nb_el_nodes_;b++)
         {
             sum_ += quad_ptr_->sh(b)*mass_flux1*JNxW_[0];
             sum_ += quad_ptr_->sh(b)*mass_flux2*JNxW_[1];
         }
     }



     std::vector<double> get_mr() {return mr_;}



 private:

     int nb_el_nodes_;
     int nb_dof_fluid_;
     int nb_comp_;
     
     model<2>& f_model;
     
     ic_bc_type& ic_bc_;
     fluid_properties& props_;
     read_setup& setup_;

     double JxW_; 
     vec JNxW_;
     double dt_;

     vec P_orig_fluid_;
     vec I_orig_fluid_;
     vec P_;
     vec I_;

     double p_, vx_, vy_, T_;
     vec Y_;

     double rho_;
     double rho_p_;

     std::vector<double>  mr_;
     double sum_;

     double tol_;
     std::shared_ptr<quad> quad_ptr_ = nullptr;
     point<2> dummy_;


  };



}/* namespace GALES */
#endif
