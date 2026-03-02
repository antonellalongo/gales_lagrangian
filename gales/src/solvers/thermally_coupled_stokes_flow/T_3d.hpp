#ifndef T_3D_HPP
#define T_3D_HPP




#include "../../fem/fem.hpp"



namespace GALES{
 
   
   
      
   



   
  template<typename ic_bc_type>
  class T<ic_bc_type, 3>
  {
    using element_type = element<3>;
    using vec = boost::numeric::ublas::vector<double>;
    using mat = boost::numeric::ublas::matrix<double>;


   public :  
 
      T(ic_bc_type& ic_bc, heat_eq_properties& props, model<3>& model)
      :
      nb_el_nodes_(model.mesh().elements()[0]->nb_nodes()),     
            
      ic_bc_(ic_bc),
      props_(props),
      setup_(model.setup()),

      JNxW_(3,0.0),
      JxW_(0.0),
      dt_(0.0), 

      P_(0.0),
      I_(0.0),

      dI_dx_(0.0),
      dI_dy_(0.0),      
      dI_dz_(0.0),      

      dP_dx_(0.0),
      dP_dy_(0.0),      
      dP_dz_(0.0),      
      
      r_(nb_el_nodes_,0.0),
      m_(nb_el_nodes_,nb_el_nodes_,0.0),
      tol_(std::numeric_limits<double>::epsilon())            
      {
        alpha_m_ = 0.5*(3.0-setup_.rho_inf())/(1.0+setup_.rho_inf());
        alpha_f_ = 1.0/(1.0+setup_.rho_inf());
        gamma_ = 0.5 + alpha_m_ - alpha_f_;
        T_ref_ = ic_bc_.T_ref(); 

        if(props_.get_material_type() == "custom")
        {
          props_.properties();
          rho_ = props_.rho();
          cp_ = props_.cp();
          kappa_ = props_.kappa();
          alpha_ = props.alpha();
          H_ = props_.H();
        }
      } 

          
  


    void get_properties(double x, double y, double z, double p,  double T)
    {
       if(props_.get_material_type() == "y-dependent-class")
       {
          props_.properties(x,y,p,T);
          rho_ = props_.rho();
          cp_ = props_.cp();
          mu_ = props_.mu();
          kappa_ = props_.kappa();
          alpha_ = props_.alpha();      
          H_ = props_.H();  
       }        
    }

    
      
 
    vec get_v_el(const vec& dofs_fluid)
    {
      vec v_el(3*nb_el_nodes_,0.0);          

      for(int i=0; i<nb_el_nodes_; i++)
        for(int j=0; j<3; j++)
          v_el[3*i+j] = dofs_fluid[4*i+j+1];

      return v_el;    
    }
     




    vec get_p_el(const vec& dofs_fluid)
    {
      vec p_el(nb_el_nodes_,0.0);          

      for(int i=0; i<nb_el_nodes_; i++)
        p_el[i] = dofs_fluid[4*i];

      return p_el;    
    }


 
  



     // This is for Euler-backward method
    void execute(const element_type& el, const std::vector<vec>& dofs_T, const vec& dofs_fluid, mat& m, vec& r)
    {
      dt_= time::get().delta_t();

      vec P_dofs = dofs_T[1];
      vec I_dofs = dofs_T[0];
      
      r_.clear();
      m_.clear();      

      auto v_el = get_v_el(dofs_fluid);
      auto p_el = get_p_el(dofs_fluid);
      double p(0.0), dp_dx(0.0), dp_dy(0.0), dp_dz(0.0);

      vec v(3, 0.0);
      vec dv_dx(3,0.0);
      vec dv_dy(3,0.0);
      vec dv_dz(3,0.0);

      for(int i=0; i<el.quad_i().size(); i++)
      {
        quad_ptr_ = el.quad_i()[i];
        JxW_ = quad_ptr_->JxW();
        
        quad_ptr_->interpolate(p_el, p);
        quad_ptr_->x_derivative_interpolate(p_el, dp_dx);
        quad_ptr_->y_derivative_interpolate(p_el, dp_dy);
        quad_ptr_->z_derivative_interpolate(p_el, dp_dz);

        quad_ptr_->interpolate(v_el, v);         
        quad_ptr_->x_derivative_interpolate(v_el, dv_dx);
        quad_ptr_->y_derivative_interpolate(v_el, dv_dy);
        quad_ptr_->z_derivative_interpolate(v_el, dv_dz);

        double vx = v[0];
        double vy = v[1];
        double vz = v[2];
        const double v1_1(dv_dx[0]), v1_2(dv_dy[0]), v1_3(dv_dz[0]);
        const double v2_1(dv_dx[1]), v2_2(dv_dy[1]), v2_3(dv_dz[1]); 
        const double v3_1(dv_dx[2]), v3_2(dv_dy[2]), v3_3(dv_dz[2]);  
        
        const double lambda = -2.0*mu_/3.0;
        double tau11 = lambda*(v1_1 + v2_2 + v3_3) + 2.0*mu_*v1_1;
        double tau22 = lambda*(v1_1 + v2_2 + v3_3) + 2.0*mu_*v2_2;
        double tau33 = lambda*(v1_1 + v2_2 + v3_3) + 2.0*mu_*v3_3;
        double tau12 = mu_*(v1_2 + v2_1); 
        double tau13 = mu_*(v1_2 + v3_3); 
        double tau23 = mu_*(v2_2 + v3_3);          
                       
        quad_ptr_->interpolate(P_dofs, P_);
        quad_ptr_->interpolate(I_dofs, I_);
        quad_ptr_->x_derivative_interpolate(I_dofs, dI_dx_);
        quad_ptr_->y_derivative_interpolate(I_dofs, dI_dy_);
        quad_ptr_->z_derivative_interpolate(I_dofs, dI_dz_);
        get_properties(el.get_x(i), el.get_y(i), el.get_z(i), p, I_);
     

              for(int b=0; b<nb_el_nodes_; b++)
              {
                   r_[b] += (quad_ptr_->sh(b)*rho_*cp_*(I_ - P_)/dt_
                          + quad_ptr_->sh(b)*rho_*cp_*vx*dI_dx_
                          + quad_ptr_->sh(b)*rho_*cp_*vy*dI_dy_
                          + quad_ptr_->sh(b)*rho_*cp_*vz*dI_dz_
                          + quad_ptr_->dsh_dx(b)*kappa_*dI_dx_
                          + quad_ptr_->dsh_dy(b)*kappa_*dI_dy_
                          + quad_ptr_->dsh_dz(b)*kappa_*dI_dz_
//                          - quad_ptr_->sh(b)*vx*dp_dx*alpha_*I_*JxW_
//                          - quad_ptr_->sh(b)*vy*dp_dy*alpha_*I_*JxW_
//                          - quad_ptr_->sh(b)*vz*dp_dz*alpha_*I_*JxW_
//                          - quad_ptr_->sh(b)*(tau11*v1_1 + tau12*v2_1 + tau12*v1_2 + tau22*v2_2 + tau33*v3_3 + tau13*v1_3 + tau31*v3_1 + tau23*v2_3 + tau23*v3_2)*JxW_
//                          - quad_ptr_->sh(b)*H_*JxW_);
              }
      
              for(int b=0; b<nb_el_nodes_; b++)
               for(int a=0; a<nb_el_nodes_; a++)
               {
                   m_(b,a) += (quad_ptr_->sh(b)*rho_*cp_*quad_ptr_->sh(a)/dt_
                            + quad_ptr_->sh(b)*rho_*cp_*vx *quad_ptr_->dsh_dx(a)
                            + quad_ptr_->sh(b)*rho_*cp_*vy *quad_ptr_->dsh_dy(a) 
                            + quad_ptr_->sh(b)*rho_*cp_*vz *quad_ptr_->dsh_dz(a) 
                            + quad_ptr_->dsh_dx(b)* kappa_ *quad_ptr_->dsh_dx(a)
                            + quad_ptr_->dsh_dy(b)* kappa_ *quad_ptr_->dsh_dy(a) 
                            + quad_ptr_->dsh_dz(b)* kappa_ *quad_ptr_->dsh_dz(a) 
//                            - quad_ptr_->sh(b)*vx*dp_dx*alpha_*quad_ptr_->sh(a)*JxW_
//                            - quad_ptr_->sh(b)*vy*dp_dy*alpha_*quad_ptr_->sh(a)*JxW_
//                            - quad_ptr_->sh(b)*vz*dp_dz*alpha_*quad_ptr_->sh(a)*JxW_);
               }                              
                               

 
         //--------------------------------------------R_LeastSquares--------------------------------------------------------------------------        
         const double tau = tau_stab(vx, vy, vz, v_el);
         double Res = rho_*cp_*((I_ - P_)/dt_ +  vx*dI_dx_ + vy*dI_dy_+ vz*dI_dz_);// - (vx*dp_dx + vy*dp_dy + vz*dp_dz)*alpha_*I_ - (tau11*v1_1 + tau12*v2_1 + tau12*v1_2 + tau22*v2_2 + tau33*v3_3 + tau13*v1_3 + tau13*v3_1 + tau23*v2_3 + tau23*v3_2 - H_);                              
                          
         for(int b=0; b<nb_el_nodes_; b++)
            r_[b] += rho_*cp_*(vx*quad_ptr_->dsh_dx(b) + vy*quad_ptr_->dsh_dy(b) + vz*quad_ptr_->dsh_dz(b))*tau*Res*JxW_;


         //--------------------------------------------M_LeastSquares--------------------------------------------------------------------------
         for(int a=0; a<nb_el_nodes_; a++)
         {
             auto dRes_dT = rho_*cp_*(quad_ptr_->sh(a)/dt_ + vx*quad_ptr_->dsh_dx(a) + vy*quad_ptr_->dsh_dy(a) + vz*quad_ptr_->dsh_dz(a));// - (vx*dp_dx + vy*dp_dy + vz*dp_dz)*alpha_*quad_ptr_->sh(a);                                        
                                            
             for(int b=0; b<nb_el_nodes_; b++)
                 m_(b,a) += rho_*cp_*(vx*quad_ptr_->dsh_dx(b) + vy*quad_ptr_->dsh_dy(b) + vz*quad_ptr_->dsh_dz(b))*tau*dRes_dT*JxW_;
         }


         //-----------------dc------------------------
         double dc(0.0);
         //if(setup_.dc_2006()) dc = dc_stab(vx,vy,vz);   

         for(int b=0;b<nb_el_nodes_;b++)
         {
             r_[b] += quad_ptr_->dsh_dx(b)*dc*dI_dx_*JxW_;
             r_[b] += quad_ptr_->dsh_dy(b)*dc*dI_dy_*JxW_;
             r_[b] += quad_ptr_->dsh_dz(b)*dc*dI_dz_*JxW_;
         }
         for(int b=0;b<nb_el_nodes_;b++)
         for(int a=0;a<nb_el_nodes_;a++)
         {
             m_(b,a) += dc*quad_ptr_->dsh_dx(b)*quad_ptr_->dsh_dx(a)*JxW_;
             m_(b,a) += dc*quad_ptr_->dsh_dy(b)*quad_ptr_->dsh_dy(a)*JxW_;
             m_(b,a) += dc*quad_ptr_->dsh_dz(b)*quad_ptr_->dsh_dz(a)*JxW_;
         }
      }                     
 
 
 
     
      if(el.on_boundary())
      {
         for(int i=0; i<el.nb_sides(); i++)
         {
           if(el.is_side_on_boundary(i))
           {
             auto bd_nodes = el.side_nodes(i);
             auto side_flag = el.side_flag(i);
   
             if(side_flag==1)
             {            
               std::vector<std::vector<double>> f_heat_flux;
               ic_bc_.get_fluid_heat_flux(bd_nodes, f_heat_flux);            
               
               for(int j=0; j<el.nb_side_gp(i); j++)
               {
                 quad_ptr_ = el.quad_b(i,j);
                 
                 vec q(3,0.0);
                 q[0] = -f_heat_flux[j][0];
                 q[1] = -f_heat_flux[j][1];
                 q[2] = -f_heat_flux[j][2];
               
                 for (int b=0; b<nb_el_nodes_; b++)
                   r_[b] += quad_ptr_->sh(b)*(q[0]+q[1]+q[2])*quad_ptr_->W_bd();
               }
             }
             else
             {        
               for(int j=0; j<el.quad_b(i).size(); j++)
               {
                   quad_ptr_ = el.quad_b(i,j);               
                   JNxW_ = quad_ptr_->JNxW();
                   quad_ptr_->interpolate(p_el, p);
                   quad_ptr_->interpolate(I_dofs, I_);
                   quad_ptr_->x_derivative_interpolate(I_dofs, dI_dx_);
                   quad_ptr_->y_derivative_interpolate(I_dofs, dI_dy_);
                   quad_ptr_->z_derivative_interpolate(I_dofs, dI_dz_);
                   get_properties(el.get_side_x(i,j), el.get_side_x(i,j), el.get_side_z(i,j), p, I_);                
                  
                   vec q(3, 0.0), K(3, -kappa_);
                   q[0] = -kappa_*dI_dx_;
                   q[1] = -kappa_*dI_dy_;             
                   q[2] = -kappa_*dI_dz_;

               if(ic_bc_.neumann_q1(bd_nodes, side_flag).first)   {  q[0] = ic_bc_.neumann_q1(bd_nodes, side_flag).second;  K[0] = 0.0;}
               if(ic_bc_.neumann_q2(bd_nodes, side_flag).first)   {  q[1] = ic_bc_.neumann_q2(bd_nodes, side_flag).second;  K[1] = 0.0;}
               if(ic_bc_.neumann_q3(bd_nodes, side_flag).first)   {  q[2] = ic_bc_.neumann_q3(bd_nodes, side_flag).second;  K[2] = 0.0;}
   

   
                   for (int b=0; b<nb_el_nodes_; b++)
                     r_[b] += quad_ptr_->sh(b)*(q[0]*JNxW_[0] + q[1]*JNxW_[1] + q[2]*JNxW_[2]);
                     
                   for(int b=0; b<nb_el_nodes_; b++)
                   for(int a=0; a<nb_el_nodes_; a++)
                     m(b,a) += quad_ptr_->sh(b)*(K[0]*quad_ptr_->dsh_dx(a)*JNxW_[0] + K[1]*quad_ptr_->dsh_dy(a)*JNxW_[1] + K[2]*quad_ptr_->dsh_dx(a)*JNxW_[2]);  
               
             }                   
           }
         }            
      }
      }

      m = m_;
      r = -r_;          
    }








      double tau_stab(double vx,  double vy, double vz, const vec& v_el)
      {
         double tau(0.0);
         const double v_nrm = sqrt(vx*vx + vy*vy + vz*vz);
         if(v_nrm < tol_) return tau;
         vec v(3,0.0);
         v[0] = vx;    v[1] = vy;  v[2] = vz;
                  
         if(setup_.tau_non_diag_comp_2019())
         {         
              vec dv_dx(3, 0.0), dv_dy(3, 0.0), dv_dz(3, 0.0);
              quad_ptr_->x_derivative_interpolate(v_el, dv_dx);
              quad_ptr_->y_derivative_interpolate(v_el, dv_dy);
              quad_ptr_->z_derivative_interpolate(v_el, dv_dz);
     
              mat del_v(3,3,0.0);
              for(int i=0; i<3; i++)
              {
                  del_v(i,0) = dv_dx[i];       del_v(i,1) = dv_dy[i];        del_v(i,2) = dv_dz[i];  
              }
              const auto alpha = quad_ptr_->alpha(v, del_v, dummy_);
              const auto h = quad_ptr_->compute_h(alpha, dummy_);
              
//              const double use =  std::min(dt_*0.5, h/(2.0*v_nrm));
//              tau = std::min(use, h*h/(12.0*nu_));
              
              const double Pe = v_nrm*h*rho_*cp_/(2.0*kappa_); 
              tau = h/(2*v_nrm)*std::min(1.0, Pe/3.0);                
         }
         
         if(setup_.tau_diag_incomp_2007())
         {
              const auto G = quad_ptr_->G();
              double use(0.0);
              for(int j=0; j<3; j++)
               for(int k=0; k<3; k++)
                 use += G(j,k)*G(j,k);
                
              double C_t(0.0);
              if(!setup_.steady_state()) C_t = 4.0;
               
              tau = sqrt(C_t/(dt_*dt_) + boost::numeric::ublas::inner_prod(v, prod(G, v)) + 9.0*use*kappa_*kappa_/(rho_*rho_*cp_*cp_));
              if(tau > tol_) tau = 1.0/tau;              
         }              
         return tau;
      }
  







      void dc_stab(double vx,  double vy,  double vz)
      {
//           if(setup_.dc_2006())
//           {  
//             const double del_T_nrm = sqrt(dI_dx_*dI_dx_ + dI_dy_*dI_dy_ + dI_dz_*dI_dz_);
//             if(del_T_nrm < tol_) return 0.0;
//             vec J(3,0.0);
//             J[0] = dI_dx_/del_T_nrm;
//             J[1] = dI_dy_/del_T_nrm;
//             J[2] = dI_dz_/del_T_nrm;
//             double h(0.0);
//             for(int i=0; i<nb_el_nodes_; i++)
//             {
//                 h += abs(J[0]*quad_ptr_->dsh_dx(i) + J[1]*quad_ptr_->dsh_dy(i) + J[2]*quad_ptr_->dsh_dz(i));
//             }
//             if(h > tol_) h = 1.0/h;
//             else return 0.0;


//             const double Res = rho_*cp_*((I_ - P_)/dt_ + vx*dI_dx_ + vy*dI_dy_ + vz*dI_dz_);
//             const double T_ref_inv = 1.0/T_ref_;
//             
//             const double T_ref_inv_Res_nrm = abs(T_ref_inv*Res);
//             const double a = abs(T_ref_inv*dI_dx_);
//             const double b = abs(T_ref_inv*dI_dy_);
//             const double c = abs(T_ref_inv*dI_dz_);

//             const double s = setup_.dc_sharp();
//             if(s == 1.0)
//             {
//               if(a*a+b*b+c*c < tol_) return 0.0;
//               else return T_ref_inv_Res_nrm*h*1.0/sqrt(a*a+b*b+c*c);
//             }  
//             else if(s == 2.0) 
//             {
//               if(T_ref_inv*I_ < tol_) return 0.0;
//               else return T_ref_inv_Res_nrm*h*h/abs(T_ref_inv*I_);
//             }  
//           }
//           else
//           {
//              return 0.0;              
//           }      
      }
  



    // gen-alpha method
    void execute(const element_type& el, const std::vector<vec>& dofs_T, mat& m, vec& r, const std::vector<vec>& dofs_T_dot)
    {
    }




   private:

    int nb_el_nodes_;
    
    ic_bc_type& ic_bc_;
    heat_eq_properties& props_;
    read_setup& setup_;

    double JxW_; 
    vec JNxW_;
    double dt_;

    double rho_, mu_, cp_, kappa_, alpha_, H_;

    double P_, I_, I_dot_;
    double dI_dx_, dI_dy_, dI_dz_;
    double dP_dx_, dP_dy_, dP_dz_;
    double T_ref_;
        
    vec r_;
    mat m_;

    double tol_;
    std::shared_ptr<quad> quad_ptr_ = nullptr;
    point<3> dummy_;    
    double alpha_f_, alpha_m_, gamma_;
  }; 






 
} 

#endif

