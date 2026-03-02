#ifndef _FLUID_2D_HPP_
#define _FLUID_2D_HPP_



#include "../../fem/fem.hpp"




namespace GALES
{



  template<typename ic_bc_type, int dim>
  class fluid{};

    



  template<typename ic_bc_type>
  class fluid<ic_bc_type, 2>
  {
    using element_type = element<2>;
    using vec = boost::numeric::ublas::vector<double>;
    using mat = boost::numeric::ublas::matrix<double>;

    public :

    fluid(ic_bc_type& ic_bc, fluid_properties& props, model<2>& model)
    :
    nb_dof_fluid_(model.mesh().nb_nd_dofs()),

    ic_bc_(ic_bc),
    props_(props),
    setup_(model.setup()),

    JNxW_(2,0.0),
    JxW_(0.0),
    dt_(0.0),

    I_dot_(nb_dof_fluid_,0.0),
    P_(nb_dof_fluid_,0.0),
    I_(nb_dof_fluid_,0.0),
    dI_dx_(nb_dof_fluid_,0.0),
    dI_dy_(nb_dof_fluid_,0.0),

    mesh_v_(2,0.0),

    alpha_(0.0),
    beta_(0.0),
    rho_(0.0),
    mu_(0.0),
    cp_(0.0),
    cv_(0.0),
    kappa_(0.0),
    sound_speed_(0.0),
    qL_dp_(0.0), 
    qL_dT_(0.0),

    U_P_(nb_dof_fluid_,0.0),
    U_(nb_dof_fluid_,0.0),
    F1_adv_(nb_dof_fluid_,0.0),
    F2_adv_(nb_dof_fluid_,0.0),
    F1_dif_(nb_dof_fluid_,0.0),
    F2_dif_(nb_dof_fluid_,0.0),
    S_(nb_dof_fluid_,0.0),

    DUDY_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    A1_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    A2_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    K11_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    K12_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    K21_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    K22_(nb_dof_fluid_,nb_dof_fluid_,0.0),
    S0_(nb_dof_fluid_,nb_dof_fluid_,0.0),

    gravity_(2,0.0),

    tol_(std::numeric_limits<double>::epsilon())
    {
       ic_bc_.body_force(gravity_);

       alpha_m_ = 0.5*(3.0-setup_.rho_inf())/(1.0+setup_.rho_inf());
       alpha_f_ = 1.0/(1.0+setup_.rho_inf());
       gamma_ = 0.5 + alpha_m_ - alpha_f_;
    }





     void assign(const vec &v, double &p, double &vx, double &vy, double &T)
     {
        p =  v[0];        vx = v[1];        vy = v[2];        T =  v[3];
     }



     void assign(const vec &v, double &p, double &vx, double &vy)
     {
        p =  v[0];        vx = v[1];        vy = v[2];       
     }
 
 


    // This is for Euler-backward method
     void get_dofs(const std::vector<vec>& dofs_fluid)
     {
         dt_= time::get().delta_t();
 
         P_orig_fluid_ = dofs_fluid[1];
         I_orig_fluid_ = dofs_fluid[0];
     }
 



    // This is for Euler-backward method with moving mesh
     void get_dofs_mm(const std::vector<vec>& dofs_elastostatic, const std::vector<vec>& dofs_fluid)
     {
         get_dofs(dofs_fluid);
         const vec I_orig_elastostatic = dofs_elastostatic[0];
 
         for(int i=0; i<nb_el_nodes_; i++)
         {
             I_ux_e_[i] = I_orig_elastostatic[2*i];
             I_uy_e_[i] = I_orig_elastostatic[2*i+1];
         }
     }
 
 




     // this is for generalized-alpha method
     void get_dofs(const std::vector<vec>& dofs_fluid, const std::vector<vec>& dofs_fluid_dot)
     {
         dt_= time::get().delta_t();
 
         P_orig_fluid_ = dofs_fluid[1];
         I_orig_fluid_ = dofs_fluid[1] + alpha_f_*(dofs_fluid[0]-dofs_fluid[1]); 
         I_orig_fluid_dot_ = dofs_fluid_dot[1] + alpha_m_*(dofs_fluid_dot[0]-dofs_fluid_dot[1]); 
     }







    // This is for generalized-alpha method with moving mesh
      void get_dofs_mm(const std::vector<vec>& dofs_elastostatic, const std::vector<vec>& dofs_fluid, const std::vector<vec>& dofs_fluid_dot)
     {
         get_dofs(dofs_fluid, dofs_fluid_dot);
         const vec I_orig_elastostatic = dofs_elastostatic[0];
 
         for(int i=0; i<nb_el_nodes_; i++)
         {
             I_ux_e_[i] = I_orig_elastostatic[2*i];
             I_uy_e_[i] = I_orig_elastostatic[2*i+1];
         }
     }




 
     void get_properties()
     {
         rho_ = props_.rho();
         mu_ = props_.mu();
         kappa_ = props_.kappa();
         sound_speed_ = props_.sound_speed();
         cv_ = props_.cv();
         cp_ = props_.cp();
         alpha_ = props_.alpha();
         beta_ = props_.beta();
        
         if(setup_.print_props())
         {
            if(setup_.isothermal()) props_.print_props_sc_isothermal();
            else props_.print_props_sc();
         }   
     }
 




     void interpolation()
     {
          quad_ptr_->interpolate(I_orig_fluid_,I_);
          quad_ptr_->x_derivative_interpolate(I_orig_fluid_,dI_dx_);
          quad_ptr_->y_derivative_interpolate(I_orig_fluid_,dI_dy_);     
     }
 
 
 
 
 
    
     void U_P()
     {
              double p,vx,vy,T;
              quad_ptr_->interpolate(P_orig_fluid_,P_);
              assign(P_,p,vx,vy,T);
              props_.properties(p, T, 0.0);           
              U(p,vx,vy,T, U_P_);     
     }
     



     void U_P_isothermal()
     {
              double p,vx,vy;
              quad_ptr_->interpolate(P_orig_fluid_,P_);
              assign(P_,p,vx,vy);
              props_.properties(p, 0.0);           
              U(p,vx,vy, U_P_);     
     }
     


     
     //This is for element interior (isothermal case)
     void flux_matrices_and_vectors_isothermal()
     {
              double p,vx,vy;
              assign(I_,p,vx,vy);
              const double shear_rate = compute_shear_rate(dI_dx_, dI_dy_);
              props_.properties(p, shear_rate);           
              get_properties();
              flux_matrices_and_vectors(p,vx,vy);    
     }
 



     //This is for element interior
     void flux_matrices_and_vectors()
     {
              double p,vx,vy,T;
              assign(I_,p,vx,vy,T);
              const double shear_rate = compute_shear_rate(dI_dx_, dI_dy_);
              props_.properties(p,T, shear_rate);           
              get_properties();
              flux_matrices_and_vectors(p,vx,vy,T);    
     }
 




     //This is for boundary elements (isothermal case) 
     void flux_matrices_and_vectors_isothermal(const std::vector<int>& bd_nodes, int side_flag)
     {
              double p,vx,vy;
              assign(I_,p,vx,vy);
              const double shear_rate = compute_shear_rate(dI_dx_, dI_dy_);
              props_.properties(p, shear_rate);           
              get_properties();
              flux_matrices_and_vectors(p,vx,vy,bd_nodes, side_flag);
     }





     //This is for boundary elements      
     void flux_matrices_and_vectors(const std::vector<int>& bd_nodes, int side_flag)
     {
              double p,vx,vy,T;
              assign(I_,p,vx,vy,T);
              const double shear_rate = compute_shear_rate(dI_dx_, dI_dy_);
              props_.properties(p,T, shear_rate);           
              get_properties();
              flux_matrices_and_vectors(p,vx,vy,T,bd_nodes, side_flag);
     }
 





     void set_el_data_size()
     {
         I_orig_fluid_dot_.resize(nb_dof_fluid_*nb_el_nodes_, false);     
         P_orig_fluid_.resize(nb_dof_fluid_*nb_el_nodes_, false);
         I_orig_fluid_.resize(nb_dof_fluid_*nb_el_nodes_, false);

         I_ux_e_.resize(nb_el_nodes_, false);
         I_uy_e_.resize(nb_el_nodes_, false);

         r_.resize(nb_dof_fluid_*nb_el_nodes_, false);
         m_.resize(nb_dof_fluid_*nb_el_nodes_, nb_dof_fluid_*nb_el_nodes_, false);
     }
    
    


 
 


     // This is for Euler-backward method
     void execute(const element_type& el, const std::vector<vec>& dofs_fluid, mat& m, vec& r)
     {
         nb_el_nodes_ = el.nb_nodes();      
         set_el_data_size();

         get_dofs(dofs_fluid);
         r_.clear();
         m_.clear();

         for(const auto& quad_ptr : el.quad_i())
         {
           quad_ptr_ = quad_ptr;
           JxW_ = quad_ptr_->JxW();   
           interpolation();
           if(setup_.isothermal())
           {
             U_P_isothermal();
             flux_matrices_and_vectors_isothermal();   
           }
           else
           {
             U_P();
             flux_matrices_and_vectors();                            
           }  
           RM_i();
         }

         if(el.on_boundary())
         {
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
                  if(setup_.isothermal()) flux_matrices_and_vectors_isothermal(bd_nodes, side_flag);
                  else flux_matrices_and_vectors(bd_nodes, side_flag);
                  RM_b();
                }
              }
            }            
         }
         m = m_;
         r = -r_;
     }
 
 
 






     // This is for Euler-backward method with moving mesh (ALE)
     void execute(const element_type& el, const std::vector<vec>& dofs_elastostatic, const std::vector<vec>& dofs_fluid, mat& m, vec& r)
     {
         nb_el_nodes_ = el.nb_nodes();      
         set_el_data_size();

         get_dofs_mm(dofs_elastostatic, dofs_fluid);
         r_.clear();
         m_.clear();

         for(int i=0; i<el.nb_gp(); i++)
         {
           quad_ptr_ = std::make_unique<quad>(el, el.gp(i), el.W_in(i));
           JxW_ = quad_ptr_->JxW();
           mesh_v_ = quad_ptr_->mesh_v(I_ux_e_, I_uy_e_, dt_);          
           interpolation();
           if(setup_.isothermal())
           {
             U_P_isothermal();
             flux_matrices_and_vectors_isothermal();   
           }
           else
           {
             U_P();
             flux_matrices_and_vectors();                            
           }  
           RM_i();
         }
      
         if(el.on_boundary())
         {
            for(int i=0; i<el.nb_sides(); i++)
            {
              if(el.is_side_on_boundary(i))
              {
                auto bd_nodes = el.side_nodes(i);
                auto side_flag = el.side_flag(i);
                
                for(int j=0; j<el.nb_side_gp(i); j++)
                {
                  quad_ptr_ = std::make_unique<quad>(el, el.side_gp(i,j), dummy_, el.W_bd(i,j));               
                  JNxW_ = quad_ptr_->JNxW();   
                  interpolation();
                  if(setup_.isothermal()) flux_matrices_and_vectors_isothermal(bd_nodes, side_flag);
                  else flux_matrices_and_vectors(bd_nodes, side_flag);
                  RM_b();
                }
              }
            }            
         }         
         m = m_;
         r = -r_;
     }








     // This is for Euler-backward method (ALE); element interior calculation 
     void RM_i()
     {
         const vec dU_dx = prod(DUDY_, dI_dx_);
         const vec dU_dy = prod(DUDY_, dI_dy_);
         const vec dU_dt = prod(DUDY_, (I_-P_)/dt_);          //(U_ - U_P_)/dt_;

     
         for (int b=0; b<nb_el_nodes_; b++)
         for (int jb=0; jb<nb_dof_fluid_; jb++)
         {
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->sh(b)*dU_dt[jb]*JxW_;
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->dsh_dx(b)*(F1_dif_[jb]-F1_adv_[jb])*JxW_;
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->dsh_dy(b)*(F2_dif_[jb]-F2_adv_[jb])*JxW_;
             r_[nb_dof_fluid_*b+jb] -= quad_ptr_->sh(b)*S_[jb]*JxW_;
             r_[nb_dof_fluid_*b+jb] -= quad_ptr_->sh(b)*(mesh_v_[0]*dU_dx[jb] + mesh_v_[1]*dU_dy[jb])*JxW_;
         }

         for(int b=0; b<nb_el_nodes_; b++)
         for(int jb=0; jb<nb_dof_fluid_; jb++)
         for(int a=0; a<nb_el_nodes_; a++)
         for(int ja=0; ja<nb_dof_fluid_; ja++)
         {
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->sh(b)* DUDY_(jb,ja) * quad_ptr_->sh(a)/dt_*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->dsh_dx(b)* A1_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->dsh_dy(b)* A2_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->dsh_dx(b)* K11_(jb,ja) * quad_ptr_->dsh_dx(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->dsh_dx(b)* K12_(jb,ja) * quad_ptr_->dsh_dy(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->dsh_dy(b)* K21_(jb,ja) * quad_ptr_->dsh_dx(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->dsh_dy(b)* K22_(jb,ja) * quad_ptr_->dsh_dy(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)* S0_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)* DUDY_(jb,ja) * (mesh_v_[0]*quad_ptr_->dsh_dx(a) 
                                                                                          + mesh_v_[1]*quad_ptr_->dsh_dy(a))*JxW_;
         }

     }







     // This is for Euler-backward method (ALE); bd element calculation
     void RM_b()
     {
         for(int b=0;b<nb_el_nodes_;b++)
         for(int j=0;j<nb_dof_fluid_;j++)
         {
             r_[nb_dof_fluid_*b+j] += quad_ptr_->sh(b)*(F1_adv_[j] - F1_dif_[j])*JNxW_[0];
             r_[nb_dof_fluid_*b+j] += quad_ptr_->sh(b)*(F2_adv_[j] - F2_dif_[j])*JNxW_[1];
         }

         for(int b=0; b<nb_el_nodes_; b++)
         for(int jb=0;jb<nb_dof_fluid_;jb++)
         for(int a=0; a<nb_el_nodes_; a++)
         for(int ja=0;ja<nb_dof_fluid_;ja++)
         {
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->sh(b)*A1_(jb,ja)*quad_ptr_->sh(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += quad_ptr_->sh(b)*A2_(jb,ja)*quad_ptr_->sh(a)*JNxW_[1]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)*K11_(jb,ja)*quad_ptr_->dsh_dx(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)*K12_(jb,ja)*quad_ptr_->dsh_dy(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)*K21_(jb,ja)*quad_ptr_->dsh_dx(a)*JNxW_[1]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= quad_ptr_->sh(b)*K22_(jb,ja)*quad_ptr_->dsh_dy(a)*JNxW_[1]; 
         }
     }












    // This is for Generalized-alpha method
     void execute(const element_type& el, const std::vector<vec>& dofs_fluid, mat& m, vec& r, const std::vector<vec>& dofs_fluid_dot)
     {
         nb_el_nodes_ = el.nb_nodes();      
         set_el_data_size();

         get_dofs(dofs_fluid, dofs_fluid_dot);
         r_.clear();
         m_.clear();

         for(const auto& quad_ptr : el.quad_i())
         {
           quad_ptr_ = quad_ptr;
           JxW_ = quad_ptr_->JxW();   
           interpolation();
           quad_ptr_->interpolate(I_orig_fluid_dot_,I_dot_);
           if(setup_.isothermal())
           {
             U_P_isothermal();
             flux_matrices_and_vectors_isothermal();   
           }
           else
           {
             U_P();
             flux_matrices_and_vectors();                            
           }  
           RM_i_gen_alpha();
         }

         if(el.on_boundary())
         {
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
                  if(setup_.isothermal()) flux_matrices_and_vectors_isothermal(bd_nodes, side_flag);
                  else flux_matrices_and_vectors(bd_nodes, side_flag);
                  RM_b_gen_alpha();
                }
              }
            }            
         }
         m = m_;
         r = -r_;
     }
 












     // This is for Generalized-alpha method with moving mesh (ALE)
     void execute(const element_type& el, const std::vector<vec>& dofs_elastostatic, const std::vector<vec>& dofs_fluid, mat& m, vec& r, const std::vector<vec>& dofs_fluid_dot)
     {
         nb_el_nodes_ = el.nb_nodes();      
         set_el_data_size();

         get_dofs_mm(dofs_elastostatic, dofs_fluid, dofs_fluid_dot);
         r_.clear();
         m_.clear();

         for(int i=0; i<el.nb_gp(); i++)
         {
           quad_ptr_ = std::make_unique<quad>(el, el.gp(i), alpha_f_, el.W_in(i));
           JxW_ = quad_ptr_->JxW();
           mesh_v_ = quad_ptr_->mesh_v(I_ux_e_, I_uy_e_, dt_);          
           interpolation();
           quad_ptr_->interpolate(I_orig_fluid_dot_,I_dot_);
           if(setup_.isothermal())
           {
             U_P_isothermal();
             flux_matrices_and_vectors_isothermal();   
           }
           else
           {
             U_P();
             flux_matrices_and_vectors();                            
           }  
           RM_i_gen_alpha();
         }
      
         if(el.on_boundary())
         {
            for(int i=0; i<el.nb_sides(); i++)
            {
              if(el.is_side_on_boundary(i))
              {
                auto bd_nodes = el.side_nodes(i);
                auto side_flag = el.side_flag(i);
                
                for(int j=0; j<el.nb_side_gp(i); j++)
                {
                  quad_ptr_ = std::make_unique<quad>(el, el.side_gp(i,j), dummy_, alpha_f_, el.W_bd(i,j));               
                  JNxW_ = quad_ptr_->JNxW();   
                  interpolation();
                  if(setup_.isothermal()) flux_matrices_and_vectors_isothermal(bd_nodes, side_flag);
                  else flux_matrices_and_vectors(bd_nodes, side_flag);
                  RM_b_gen_alpha();
                }
              }
            }            
         }         
         m = m_;
         r = -r_;
     }








    // This is for Generalized-alpha method (ALE); element interior calculation 
    void RM_i_gen_alpha()
    {
         const vec dU_dx = prod(DUDY_, dI_dx_);
         const vec dU_dy = prod(DUDY_, dI_dy_);
         const vec dU_dt = prod(DUDY_, I_dot_);
         const double coeff = alpha_f_* gamma_*dt_;
     
         for (int b=0; b<nb_el_nodes_; b++)
         for (int jb=0; jb<nb_dof_fluid_; jb++)
         {
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->sh(b)*dU_dt[jb]*JxW_;
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->dsh_dx(b)*(F1_dif_[jb]-F1_adv_[jb])*JxW_;
             r_[nb_dof_fluid_*b+jb] += quad_ptr_->dsh_dy(b)*(F2_dif_[jb]-F2_adv_[jb])*JxW_;
             r_[nb_dof_fluid_*b+jb] -= quad_ptr_->sh(b)*S_[jb]*JxW_;
             r_[nb_dof_fluid_*b+jb] -= quad_ptr_->sh(b)*(mesh_v_[0]*dU_dx[jb] + mesh_v_[1]*dU_dy[jb])*JxW_;
         }

         for(int b=0; b<nb_el_nodes_; b++)
         for(int jb=0; jb<nb_dof_fluid_; jb++)
         for(int a=0; a<nb_el_nodes_; a++)
         for(int ja=0; ja<nb_dof_fluid_; ja++)
         {
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += alpha_m_*quad_ptr_->sh(b)* DUDY_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->dsh_dx(b)* A1_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->dsh_dy(b)* A2_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->dsh_dx(b)* K11_(jb,ja) * quad_ptr_->dsh_dx(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->dsh_dx(b)* K12_(jb,ja) * quad_ptr_->dsh_dy(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->dsh_dy(b)* K21_(jb,ja) * quad_ptr_->dsh_dx(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->dsh_dy(b)* K22_(jb,ja) * quad_ptr_->dsh_dy(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)* S0_(jb,ja) * quad_ptr_->sh(a)*JxW_;
             m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)* DUDY_(jb,ja) * (mesh_v_[0]*quad_ptr_->dsh_dx(a) 
                                                                                                + mesh_v_[1]*quad_ptr_->dsh_dy(a))*JxW_;
         }

     }








     // This is for Generalized-alpha method (ALE); bd element calculation
     void RM_b_gen_alpha()
     {
         const double coeff = alpha_f_* gamma_*dt_;

         for(int b=0;b<nb_el_nodes_;b++)
         for(int j=0;j<nb_dof_fluid_;j++)
         {
             r_[nb_dof_fluid_*b+j] += quad_ptr_->sh(b)*(F1_adv_[j] - F1_dif_[j])*JNxW_[0];
             r_[nb_dof_fluid_*b+j] += quad_ptr_->sh(b)*(F2_adv_[j] - F2_dif_[j])*JNxW_[1];
         }

         for(int b=0; b<nb_el_nodes_; b++)
         for(int jb=0;jb<nb_dof_fluid_;jb++)
         for(int a=0; a<nb_el_nodes_; a++)
         for(int ja=0;ja<nb_dof_fluid_;ja++)
         {
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->sh(b)*A1_(jb,ja)*quad_ptr_->sh(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) += coeff*quad_ptr_->sh(b)*A2_(jb,ja)*quad_ptr_->sh(a)*JNxW_[1]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)*K11_(jb,ja)*quad_ptr_->dsh_dx(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)*K12_(jb,ja)*quad_ptr_->dsh_dy(a)*JNxW_[0]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)*K21_(jb,ja)*quad_ptr_->dsh_dx(a)*JNxW_[1]; 
            m_(nb_dof_fluid_*b+jb,nb_dof_fluid_*a+ja) -= coeff*quad_ptr_->sh(b)*K22_(jb,ja)*quad_ptr_->dsh_dy(a)*JNxW_[1]; 
         }
     }











     //this is called to generate U_P_, U_ and U_ref_
     void U(double p,  double vx,  double vy, double T, vec& u)
     {
         double rho =  props_.rho();
         double cv = props_.cv();
         double E = cv*T + 0.5*(vx*vx+vy*vy);

         u[0] = rho;
         u[1] = rho*vx;
         u[2] = rho*vy;
         u[3] = rho*E - qL_dp_*p - qL_dT_*T;
     }





     void flux_matrices_and_vectors(double p, double vx, double vy, double T)
     {
         const double E = cv_*T + 0.5*(vx*vx + vy*vy);
         const double drho_dp = rho_*beta_;
         const double drho_dT = -rho_*alpha_;
         const double de_dp =  (beta_*p - alpha_*T)/rho_;
         const double de_dT =  cp_ - p*alpha_/rho_;
         
         //------------------------------------------------------------------------
         DUDY_.clear();
         DUDY_(0,0) = drho_dp;
         DUDY_(0,3) = drho_dT;

         DUDY_(1,0) = drho_dp*vx;
         DUDY_(1,1) = rho_;
         DUDY_(1,3) = drho_dT*vx;

         DUDY_(2,0) = drho_dp*vy;
         DUDY_(2,2) = rho_;
         DUDY_(2,3) = drho_dT*vy;

         DUDY_(3,0) = drho_dp*E + rho_*de_dp - qL_dp_;
         DUDY_(3,1) = rho_*vx;
         DUDY_(3,2) = rho_*vy;
         DUDY_(3,3) = drho_dT*E + rho_*de_dT - qL_dT_;



         //------------------------------------------------------------------------
         A1_.clear();
         A1_(0,0)  = drho_dp*vx;
         A1_(0,1) = rho_;
         A1_(0,3)  = drho_dT*vx;

         A1_(1,0)  = drho_dp*vx*vx+1.0;
         A1_(1,1) = 2.0*rho_*vx;
         A1_(1,3)  = drho_dT*vx*vx;

         A1_(2,0)  = drho_dp*vy*vx;
         A1_(2,1) = rho_*vy;
         A1_(2,2) = rho_*vx;
         A1_(2,3)  = drho_dT*vy*vx;

         A1_(3,0)  = vx + vx*(drho_dp*E + rho_*de_dp);
         A1_(3,1) = p + rho_*E + rho_*vx*vx;
         A1_(3,2) = rho_*vx*vy;
         A1_(3,3)  = vx*(drho_dT*E + rho_*de_dT);




         //------------------------------------------------------------------------
         A2_.clear();
         A2_(0,0)  = drho_dp*vy;
         A2_(0,2) = rho_;
         A2_(0,3)  = drho_dT*vy;

         A2_(1,0)  = drho_dp*vx*vy;
         A2_(1,1) = rho_*vy;
         A2_(1,2) = rho_*vx;
         A2_(1,3)  = drho_dT*vx*vy;

         A2_(2,0)  = drho_dp*vy*vy+1.0;
         A2_(2,2) = 2.0*rho_*vy;
         A2_(2,3)  = drho_dT*vy*vy;

         A2_(3,0)  = vy + vy*(drho_dp*E + rho_*de_dp);
         A2_(3,1) = rho_*vx*vy;
         A2_(3,2) = p + rho_*E + rho_*vy*vy;
         A2_(3,3)  = vy*(drho_dT*E + rho_*de_dT);


       
       
       


         //------------------------------------------------------------------------
         K11_.clear(); K12_.clear(); 
         K21_.clear(); K22_.clear(); 

         const double lambda = -2.0*mu_/3.0;

         K11_(1,1) = lambda + 2*mu_;
         K11_(2,2) = mu_;
         K11_(3,1) = (lambda + 2*mu_)*vx;
         K11_(3,2) = mu_*vy;
         K11_(3,3) =  kappa_;

         K12_(1,2) = lambda;
         K12_(2,1) =  mu_;
         K12_(3,1) = mu_*vy;
         K12_(3,2) = lambda*vx;

         K21_(1,2) = mu_;
         K21_(2,1) = lambda;
         K21_(3,1) = lambda*vy;
         K21_(3,2) = mu_*vx;

         K22_(1,1) = mu_;
         K22_(2,2) = lambda + 2*mu_;
         K22_(3,1) = mu_*vx;
         K22_(3,2) = (lambda + 2*mu_)*vy;
         K22_(3,3) =  kappa_;

         S0_.clear();
         S0_(3,1) = rho_*gravity_[0];
         S0_(3,2) = rho_*gravity_[1];

         U(p,vx,vy,T,U_);
         
                  

         F1_adv_[0] = rho_*vx;
         F1_adv_[1] = rho_*vx*vx + p;
         F1_adv_[2] = rho_*vx*vy;
         F1_adv_[3] = vx*(rho_*E+p);

         F2_adv_[0] = rho_*vy;
         F2_adv_[1] = rho_*vy*vx;
         F2_adv_[2] = rho_*vy*vy + p;
         F2_adv_[3] = vy*(rho_*E+p);

         S_[1] = rho_*gravity_[0];
         S_[2] = rho_*gravity_[1];
         S_[3] = rho_*(gravity_[0]*vx + gravity_[1]*vy);

         F1_dif_ =  prod(K11_,dI_dx_) + prod(K12_,dI_dy_);
         F2_dif_ =  prod(K21_,dI_dx_) + prod(K22_,dI_dy_);
     }






     void flux_matrices_and_vectors(double p, double vx, double vy, double T, const std::vector<int>& bd_nodes, int side_flag)
     {
         flux_matrices_and_vectors(p,vx,vy,T);

         const double E = cv_*T + 0.5*(vx*vx + vy*vy);
         const double de_dp =  (beta_*p - alpha_*T)/rho_;
         const double de_dT =  cp_ - p*alpha_/rho_;

         if(ic_bc_.mass_flux1(bd_nodes, side_flag).first)
         {
            const double mass_flux1 = ic_bc_.mass_flux1(bd_nodes, side_flag).second;
         
            F1_adv_.clear();
            F1_adv_[0] = mass_flux1;
            F1_adv_[1] = mass_flux1*vx + p;
            F1_adv_[2] = mass_flux1*vy;
            F1_adv_[3] = mass_flux1*E + p*vx;         

            A1_.clear();
            A1_(1,0)  = 1.0;
            A1_(1,1) = mass_flux1;
            A1_(2,2) = mass_flux1;
            A1_(3,0)  = vx + mass_flux1*de_dp;
            A1_(3,1) = p + mass_flux1*vx;
            A1_(3,2) = mass_flux1*vy;
            A1_(3,3)  = mass_flux1*de_dT;
         }    


         if(ic_bc_.mass_flux2(bd_nodes, side_flag).first)
         {
            const double mass_flux2 = ic_bc_.mass_flux2(bd_nodes, side_flag).second;
         
            F2_adv_.clear();
            F2_adv_[0] = mass_flux2;
            F2_adv_[1] = mass_flux2*vx;
            F2_adv_[2] = mass_flux2*vy + p;
            F2_adv_[3] = mass_flux2*E + p*vy;         

            A2_.clear();
            A2_(1,1) = mass_flux2;
            A2_(2,0)  = 1.0;
            A2_(2,2) = mass_flux2;
            A2_(3,0)  = vy + mass_flux2*de_dp;
            A2_(3,1) = mass_flux2*vx;
            A2_(3,2) = p + mass_flux2*vy;
            A2_(3,3)  = mass_flux2*de_dT;
         }    


         const double vx_x(dI_dx_[1]), vx_y(dI_dy_[1]);
         const double vy_x(dI_dx_[2]), vy_y(dI_dy_[2]);
         const double T_x(dI_dx_[3]),  T_y(dI_dy_[3]);

         const double lambda = -2.0*mu_/3.0;
         double tau11 = lambda*(vx_x + vy_y) + 2.0*mu_*vx_x;
         double tau22 = lambda*(vx_x + vy_y) + 2.0*mu_*vy_y;
         double tau12 = mu_*(vx_y + vy_x);
         double q1 = -kappa_*T_x;
         double q2 = -kappa_*T_y;

         if(ic_bc_.neumann_tau11(bd_nodes, side_flag).first)    tau11 = ic_bc_.neumann_tau11(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_tau22(bd_nodes, side_flag).first)    tau22 = ic_bc_.neumann_tau22(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_tau12(bd_nodes, side_flag).first)    tau12 = ic_bc_.neumann_tau12(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_q1(bd_nodes, side_flag).first)       q1 = ic_bc_.neumann_q1(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_q2(bd_nodes, side_flag).first)       q2 = ic_bc_.neumann_q2(bd_nodes, side_flag).second;

         F1_dif_[1] = tau11;
         F1_dif_[2] = tau12;
         F1_dif_[3] = tau11*vx + tau12*vy - q1;

         F2_dif_[1] = tau12;
         F2_dif_[2] = tau22;
         F2_dif_[3] = tau12*vx + tau22*vy - q2 ;

         if(ic_bc_.neumann_tau11(bd_nodes, side_flag).first)
         {
           K11_(1, 1) = 0.0;
           K12_(1, 2) = 0.0;
           K11_(3, 1) = 0.0;
           K12_(3, 2) = 0.0;
         }

         if(ic_bc_.neumann_tau22(bd_nodes, side_flag).first)
         {
           K21_(2, 1) = 0.0;
           K22_(2, 2) = 0.0;
           K21_(3, 1) = 0.0;
           K22_(3, 2) = 0.0;
         }

         if(ic_bc_.neumann_tau12(bd_nodes, side_flag).first)
         {
           K11_(2, 2) = 0.0;
           K12_(2, 1) = 0.0;
           K21_(1, 2) = 0.0;
           K22_(1, 1) = 0.0;
           K11_(3, 2) = 0.0;
           K12_(3, 1) = 0.0;
           K21_(3, 2) = 0.0;
           K22_(3, 1) = 0.0;
         }

         if(ic_bc_.neumann_q1(bd_nodes, side_flag).first)
           K11_(3, 3) =  0.0;

         if(ic_bc_.neumann_q2(bd_nodes, side_flag).first)
           K22_(3, 3) =  0.0;      

     }














     //this is called to generate U_P_, U_ and U_ref_
     void U(double p,  double vx,  double vy, vec& u)
     {
         double rho =  props_.rho();

         u[0] = rho;
         u[1] = rho*vx;
         u[2] = rho*vy;
     }





     void flux_matrices_and_vectors(double p, double vx, double vy)
     {
         const double drho_dp = rho_*beta_;
         
         //------------------------------------------------------------------------
         DUDY_.clear();
         DUDY_(0,0) = drho_dp;

         DUDY_(1,0) = drho_dp*vx;
         DUDY_(1,1) = rho_;

         DUDY_(2,0) = drho_dp*vy;
         DUDY_(2,2) = rho_;



         //------------------------------------------------------------------------
         A1_.clear();
         A1_(0,0)  = drho_dp*vx;
         A1_(0,1) = rho_;

         A1_(1,0)  = drho_dp*vx*vx+1.0;
         A1_(1,1) = 2.0*rho_*vx;

         A1_(2,0)  = drho_dp*vy*vx;
         A1_(2,1) = rho_*vy;
         A1_(2,2) = rho_*vx;





         //------------------------------------------------------------------------
         A2_.clear();
         A2_(0,0)  = drho_dp*vy;
         A2_(0,2) = rho_;

         A2_(1,0)  = drho_dp*vx*vy;
         A2_(1,1) = rho_*vy;
         A2_(1,2) = rho_*vx;

         A2_(2,0)  = drho_dp*vy*vy+1.0;
         A2_(2,2) = 2.0*rho_*vy;

       
       
       


         //------------------------------------------------------------------------
         K11_.clear(); K12_.clear(); 
         K21_.clear(); K22_.clear(); 

         const double lambda = -2.0*mu_/3.0;

         K11_(1,1) = lambda + 2*mu_;
         K11_(2,2) = mu_;

         K12_(1,2) = lambda;
         K12_(2,1) =  mu_;

         K21_(1,2) = mu_;
         K21_(2,1) = lambda;

         K22_(1,1) = mu_;
         K22_(2,2) = lambda + 2*mu_;         

         S0_.clear();

         U(p,vx,vy,U_);
         
                  

         F1_adv_[0] = rho_*vx;
         F1_adv_[1] = rho_*vx*vx + p;
         F1_adv_[2] = rho_*vx*vy;

         F2_adv_[0] = rho_*vy;
         F2_adv_[1] = rho_*vy*vx;
         F2_adv_[2] = rho_*vy*vy + p;

         S_[1] = rho_*gravity_[0];
         S_[2] = rho_*gravity_[1];

         F1_dif_ =  prod(K11_,dI_dx_) + prod(K12_,dI_dy_);
         F2_dif_ =  prod(K21_,dI_dx_) + prod(K22_,dI_dy_);
     }






     void flux_matrices_and_vectors(double p, double vx, double vy, const std::vector<int>& bd_nodes, int side_flag)
     {
         flux_matrices_and_vectors(p,vx,vy);


         if(ic_bc_.mass_flux1(bd_nodes, side_flag).first)
         {
            const double mass_flux1 = ic_bc_.mass_flux1(bd_nodes, side_flag).second;
         
            F1_adv_.clear();
            F1_adv_[0] = mass_flux1;
            F1_adv_[1] = mass_flux1*vx + p;
            F1_adv_[2] = mass_flux1*vy;

            A1_.clear();
            A1_(1,0)  = 1.0;
            A1_(1,1) = mass_flux1;
            A1_(2,2) = mass_flux1;
         }    


         if(ic_bc_.mass_flux2(bd_nodes, side_flag).first)
         {
            const double mass_flux2 = ic_bc_.mass_flux2(bd_nodes, side_flag).second;
         
            F2_adv_.clear();
            F2_adv_[0] = mass_flux2;
            F2_adv_[1] = mass_flux2*vx;
            F2_adv_[2] = mass_flux2*vy + p;

            A2_.clear();
            A2_(1,1) = mass_flux2;
            A2_(2,0)  = 1.0;
            A2_(2,2) = mass_flux2;
         }    


         const double vx_x(dI_dx_[1]), vx_y(dI_dy_[1]);
         const double vy_x(dI_dx_[2]), vy_y(dI_dy_[2]);

         const double lambda = -2.0*mu_/3.0;
         double tau11 = lambda*(vx_x + vy_y) + 2.0*mu_*vx_x;
         double tau22 = lambda*(vx_x + vy_y) + 2.0*mu_*vy_y;
         double tau12 = mu_*(vx_y + vy_x); 

         if(ic_bc_.neumann_tau11(bd_nodes, side_flag).first)  tau11 = ic_bc_.neumann_tau11(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_tau22(bd_nodes, side_flag).first)  tau22 = ic_bc_.neumann_tau22(bd_nodes, side_flag).second;
         if(ic_bc_.neumann_tau12(bd_nodes, side_flag).first)  tau12 = ic_bc_.neumann_tau12(bd_nodes, side_flag).second;
         
         F1_dif_[1] = tau11;
         F1_dif_[2] = tau12;

         F2_dif_[1] = tau12;
         F2_dif_[2] = tau22;

         if(ic_bc_.neumann_tau11(bd_nodes, side_flag).first)
         {
           K11_(1, 1) = 0.0;
           K12_(1, 2) = 0.0;
         }

         if(ic_bc_.neumann_tau22(bd_nodes, side_flag).first)
         {
           K21_(2, 1) = 0.0;
           K22_(2, 2) = 0.0;
         }

         if(ic_bc_.neumann_tau12(bd_nodes, side_flag).first)
         {
           K11_(2, 2) = 0.0;
           K12_(2, 1) = 0.0;
           K21_(1, 2) = 0.0;
           K22_(1, 1) = 0.0;
         }
     }












 private:

     int nb_el_nodes_;
     int nb_dof_fluid_;

     ic_bc_type& ic_bc_;
     fluid_properties& props_;
     read_setup& setup_;

     double JxW_; 
     vec JNxW_;
     double dt_;

     vec I_orig_fluid_dot_;
     vec I_dot_;

     vec P_orig_fluid_;
     vec I_orig_fluid_;
     vec P_;
     vec I_;
     vec dI_dx_;
     vec dI_dy_;

     vec I_ux_e_;
     vec I_uy_e_;
     vec mesh_v_;

     double rho_;
     double mu_;
     double cp_, cv_;
     double kappa_;
     double sound_speed_;
     double beta_, alpha_;
     double qL_dp_, qL_dT_;

     vec U_P_;
     vec U_;
     vec F1_adv_;
     vec F2_adv_;
     vec F1_dif_;
     vec F2_dif_;
     vec S_;

     mat DUDY_;
     mat A1_,A2_;
     mat K11_,K12_,K21_,K22_;
     mat S0_;

     vec gravity_;

     vec  r_;
     mat  m_;

     double tol_;
     std::shared_ptr<quad> quad_ptr_ = nullptr;
     point<2> dummy_;
     double alpha_f_, alpha_m_, gamma_;


  };



}/* namespace GALES */
#endif
