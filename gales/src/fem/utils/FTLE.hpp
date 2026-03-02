#ifndef FTLE_HPP
#define FTLE_HPP




#include "boost/numeric/ublas/vector.hpp"
#include "boost/tuple/tuple.hpp"
#include <vector>
#include "../base/read_setup.hpp"



namespace GALES{

  
  
  
  template<int dim>
  class FTLE 
  {
     using vec = std::vector<double>;

    public:

     FTLE(read_setup& setup, Mesh<dim>& mesh)
     : 
     setup_(setup), mesh_(mesh)
     {
        std::stringstream strstream;
        strstream << setup.postprocessing_path() << "/input/FTLE.txt";
        std::ifstream fin(strstream.str());
        
        fin >> n_population_;
        
        x_.resize(n_population_,0.0);
        y_.resize(n_population_,0.0);
        el_.resize(n_population_,0);
        found_el_.resize(n_population_,true);
        p_.resize(n_population_, 0.0);
        T_.resize(n_population_, 0.0);
        Y_.resize(n_population_, 0.0);
        wf0_.resize(n_population_, 0.0);
        wf1_.resize(n_population_, 0.0);
        wf2_.resize(n_population_, 0.0);
        wf3_.resize(n_population_, 0.0);
        wf4_.resize(n_population_, 0.0);
        
        for (int i=0; i<n_population_; i++)       
          fin >> x_[i] >> y_[i];
        fin.close();
        
        for (int i=0; i<n_population_; i++)
        {
           point<2> p(x_[i], y_[i]);
           
           bool found = false;
           for (const auto& el : mesh_.elements())
           {
              if (el->point_in_triangle_barycentric(p)) 
              {
                 el_[i] = el->gid();
                 found = true;
                 break;
              }
           }
           if (!found) 
           {
              std::cerr<<"Element not found"<<std::endl;
              std::cerr<<x_[i]<<" "<<y_[i]<<std::endl;
              found_el_[i] = false;
           }
        }
        
        make_dirs("lagrangian/FTLE/x");   
        make_dirs("lagrangian/FTLE/y");
        make_dirs("lagrangian/FTLE/p");
        make_dirs("lagrangian/FTLE/T");
        make_dirs("lagrangian/FTLE/Y");
        make_dirs("lagrangian/FTLE/wf_melt");
        make_dirs("lagrangian/FTLE/wf_H2O_l");
        make_dirs("lagrangian/FTLE/wf_CO2_l");
        make_dirs("lagrangian/FTLE/wf_H2O_g");
        make_dirs("lagrangian/FTLE/wf_CO2_g");
        write_trajectory();
             
     }



     void execute(std::vector<double>& dofs) 
     {   
        for (int i=0; i<el_.size(); i++)
        {           
           if(found_el_[i])
           {      
              double vx = mesh_.elements()[el_[i]]->interpolate(1, x_[i], y_[i], dofs);
              double vy = mesh_.elements()[el_[i]]->interpolate(2, x_[i], y_[i], dofs);
               
              double dt = time::get().delta_t();
              x_[i] = x_[i] + vx*dt;
              y_[i] = y_[i] + vy*dt;
              point<2> p(x_[i], y_[i]);
           
              if (!mesh_.elements()[el_[i]]->point_in_triangle_barycentric(p))
              {
                 bool found = false;
                 for (const auto& el : mesh_.elements())
                 {
                    if (el->point_in_triangle_barycentric(p)) 
                    {
                       el_[i] = el->gid();
                       found = true;
                       break;
                    }
                 }
                 if (!found) 
                 {
                    std::cerr<<"Element not found"<<std::endl;
                    std::cerr<<x_[i]<<" "<<y_[i]<<std::endl;
                    found_el_[i] = false;
                 }
              }
           }           
        }
        write_trajectory();
     }
     


     void execute(std::vector<double>& dofs, fluid_properties& props) 
     {
        for (int i=0; i<el_.size(); i++)
        {           
           if(found_el_[i])
           {
              std::vector<double> p(3);
              for (int j=0; j<3; j++)
                 p[j] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()];
              p_[i] = mesh_.elements()[el_[i]]->interpolate(p, x_[i], y_[i]);
              
              std::vector<double> T(3);
              for (int j=0; j<3; j++)
                 T[j] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()+3];
              T_[i] = mesh_.elements()[el_[i]]->interpolate(T, x_[i], y_[i]);
              
              std::vector< boost::numeric::ublas::vector<double> > Y(3);
              std::vector<double> Y0(3);
              for (int j=0; j<3; j++)
                 {
                    Y[j].resize(2,0.0);
                    Y[j][0] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()+4];
                    Y[j][1] = 1.0 - Y[j][0];
                    Y0[j] = Y[j][0];
                 }
              Y_[i] = mesh_.elements()[el_[i]]->interpolate(Y0, x_[i], y_[i]);
                 
              std::vector<double> wf0_node(3), wf1_node(3), wf2_node(3), wf3_node(3), wf4_node(3);
              for (int j=0; j<3; j++)
                 {
                    props.properties(p[j],T[j],Y[j], 0.0);  // fluid_mc
                    wf0_node[j] = props.wf(0);///   wt of melt(l)/ wt of magma;  wt of melt(l) = wt of melt
                    wf1_node[j] = props.wf(1);///  wt of h2O(l)/ wt of magma
                    wf2_node[j] = props.wf(2);///  wt of CO2(l)/ wt of magma
                    wf3_node[j] = props.wf(3);///  wt of h2O(g)/ wt of magma
                    wf4_node[j] = props.wf(4);///  wt of CO2(g)/ wt of magma
                 }
                                    
                 wf0_[i] = mesh_.elements()[el_[i]]->interpolate(wf0_node, x_[i], y_[i]);
                 wf1_[i] = mesh_.elements()[el_[i]]->interpolate(wf1_node, x_[i], y_[i]);
                 wf2_[i] = mesh_.elements()[el_[i]]->interpolate(wf2_node, x_[i], y_[i]);
                 wf3_[i] = mesh_.elements()[el_[i]]->interpolate(wf3_node, x_[i], y_[i]);
                 wf4_[i] = mesh_.elements()[el_[i]]->interpolate(wf4_node, x_[i], y_[i]);
           }
        }
        write_comp();
     }
               
              



    void write_trajectory()
    {
       std::string s = double_to_string_trim(time::get().t(), 2);
       write_binary_double_column("lagrangian/FTLE/x/" + s, x_);
       write_binary_double_column("lagrangian/FTLE/y/" + s, y_);
    }
    



    void write_comp()
    {
       std::string s = double_to_string_trim(time::get().t(), 2);
       write_binary_double_column("lagrangian/FTLE/p/" + s, p_);
       write_binary_double_column("lagrangian/FTLE/T/" + s, T_);
       write_binary_double_column("lagrangian/FTLE/Y/" + s, Y_);
       write_binary_double_column("lagrangian/FTLE/wf_melt/" + s, wf0_);
       write_binary_double_column("lagrangian/FTLE/wf_H2O_l/" + s, wf1_);
       write_binary_double_column("lagrangian/FTLE/wf_CO2_l/" + s, wf2_);
       write_binary_double_column("lagrangian/FTLE/wf_H2O_g/" + s, wf3_);
       write_binary_double_column("lagrangian/FTLE/wf_CO2_g/" + s, wf4_);       
    }
 
 
 
 
     private:     
     read_setup& setup_;
     Mesh<dim>& mesh_; 
     int n_population_;
     std::vector<double> x_, y_;
     std::vector<int> el_; 
     std::vector<bool> found_el_;
     std::vector<double> p_, T_, Y_;
     std::vector<double> wf0_, wf1_, wf2_, wf3_, wf4_;

  }; 




}
#endif
