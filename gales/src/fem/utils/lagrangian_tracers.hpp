#ifndef LAGRANGIAN_TRACERS_HPP
#define LAGRANGIAN_TRACERS_HPP




#include "boost/numeric/ublas/vector.hpp"
#include "boost/tuple/tuple.hpp"
#include <vector>
#include "../base/read_setup.hpp"



namespace GALES{

  
  

  
  template<int dim>
  class lagrangian 
  {
     using vec = std::vector<double>;

    public:

     lagrangian(fluid_properties& props, read_setup& setup, Mesh<dim>& mesh, const int n_population, read_geom& geom)
     : 
     setup_(setup), nb_comp_(props.nb_comp()), dt_(time::get().delta_t()), mesh_(mesh), geom_(geom)
     {
        if (!setup.restart())
        {
           if (geom_.do_uch())
           for (const auto& p : geom_.uch())
              for (const auto& el : mesh_.elements())
               {
                   if (point_in_element(*el, p)) 
                   {
                      x_.push_back(p.get_x());
                      y_.push_back(p.get_y());
                      el_.push_back(el->gid());
                      found_el_.push_back(true);
                      //std::cerr<<el->gid()<<" "<<x<<" "<<y<<std::endl;
                      break;
                   }
                }
             
           if (geom_.do_lch())
           for (const auto& p : geom_.lch())
              for (const auto& el : mesh_.elements())
               {
                   if (point_in_element(*el, p)) 
                   {
                      x_.push_back(p.get_x());
                      y_.push_back(p.get_y());
                      el_.push_back(el->gid());
                      found_el_.push_back(true);
                      //std::cerr<<el->gid()<<" "<<x<<" "<<y<<std::endl;
                      break;
                   }
                }     
             
           if (geom_.do_cond())
           for (const auto& p : geom_.cond())
              for (const auto& el : mesh_.elements())
               {
                   if (point_in_element(*el, p)) 
                   {
                      x_.push_back(p.get_x());
                      y_.push_back(p.get_y());
                      el_.push_back(el->gid());
                      found_el_.push_back(true);
                      //std::cerr<<el->gid()<<" "<<x<<" "<<y<<std::endl;
                      break;
                   }
                }  
        }  
        else
        {
           std::string path_x, path_y;
           std::string s = double_to_string_trim(time::get().t()-time::get().delta_t(), 2);
           if (geom_.do_uch())
           {
              path_x = "lagrangian/uniform/uch/x/" + s;
              path_y = "lagrangian/uniform/uch/y/" + s;
           }
           if (geom_.do_lch())
           {
              path_x = "lagrangian/uniform/lch/x/" + s;
              path_y = "lagrangian/uniform/lch/y/" + s;
           }
           if (geom_.do_cond())
           {
              path_x = "lagrangian/uniform/cond/x/" + s;
              path_y = "lagrangian/uniform/cond/y/" + s;
           }
           x_ = read_binary_double_column(path_x); 
           y_ = read_binary_double_column(path_y); 
           for (int i=0; i<x_.size(); i++)
           {
              point<2> p(x_[i],y_[i]);
              for (const auto& el : mesh_.elements())
              {
                 if (point_in_element(*el, p)) 
                   {
                      el_.push_back(el->gid());
                      found_el_.push_back(true);
                      //std::cerr<<el->gid()<<" "<<x<<" "<<y<<std::endl;
                      break;
                   }
                }
             }
          } 

        p_.resize(el_.size(), 0.0);
        T_.resize(el_.size(), 0.0);
        Y_.resize(el_.size(), 0.0);
        wf0_.resize(el_.size(), 0.0);
        wf1_.resize(el_.size(), 0.0);
        wf2_.resize(el_.size(), 0.0);
        wf3_.resize(el_.size(), 0.0);
        wf4_.resize(el_.size(), 0.0);
        
        if (geom_.do_uch()) root_.push_back("uch");
        if (geom_.do_lch()) root_.push_back("lch");
        if (geom_.do_cond()) root_.push_back("cond");
        
        for (int j=0; j<root_.size(); j++)
        {
           make_dirs("lagrangian/uniform/" + root_[j] + "/x");   
           make_dirs("lagrangian/uniform/" + root_[j] + "/y");
           make_dirs("lagrangian/uniform/" + root_[j] + "/p");
           make_dirs("lagrangian/uniform/" + root_[j] + "/T");
           make_dirs("lagrangian/uniform/" + root_[j] + "/Y");
           make_dirs("lagrangian/uniform/" + root_[j] + "/wf_melt");
           make_dirs("lagrangian/uniform/" + root_[j] + "/wf_H2O_l");
           make_dirs("lagrangian/uniform/" + root_[j] + "/wf_CO2_l");
           make_dirs("lagrangian/uniform/" + root_[j] + "/wf_H2O_g");
           make_dirs("lagrangian/uniform/" + root_[j] + "/wf_CO2_g");
        }
        write_trajectory();
             
     }



     void execute(std::vector<double>& dofs) 
     {  
        dt_ = time::get().delta_t();
        for (int i=0; i<el_.size(); i++)
        {           
           if(found_el_[i])
           {                   
              double vx;
              if (!interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], dofs, 1, vx))
              std::cerr<<"Error in interpolation at element "<<mesh_.elements()[el_[i]]->gid()<<std::endl;
              double vy;
              interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], dofs, 2, vy);
              
              x_[i] = x_[i] + vx*dt_;
              y_[i] = y_[i] + vy*dt_;          
              point<2> p(x_[i], y_[i]);
    
              if (!point_in_element(*mesh_.elements()[el_[i]], p));
              {
                 bool found = false;
                 for (const auto& el : mesh_.elements())
                 {
                    if (point_in_element(*el, p)) 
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
        const int nb_nodes = mesh_.elements()[0]->nb_nodes();
        for (int i=0; i<el_.size(); i++)
        {           
           if(found_el_[i])
           {
              std::vector<double> p(nb_nodes);
              for (int j=0; j<nb_nodes; j++)
                 p[j] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()];
              if(!interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], p, p_[i]))
              std::cerr<<"Error in interpolation at element "<<mesh_.elements()[el_[i]]->gid()<<std::endl;
              
              std::vector<double> T(nb_nodes);
              for (int j=0; j<nb_nodes; j++)
                 T[j] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()+3];
              interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], T, T_[i]);
               
              std::vector< boost::numeric::ublas::vector<double> > Y(nb_nodes);
              std::vector<double> Y0(nb_nodes);
              for (int j=0; j<nb_nodes; j++)
                 {
                    Y[j].resize(2,0.0);
                    Y[j][0] = dofs[mesh_.elements()[el_[i]]->el_node_vec(static_cast<int>(j))->first_dof_gid()+4];
                    Y[j][1] = 1.0 - Y[j][0];
                    Y0[j] = Y[j][0];
                 }
              interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], Y0, Y_[i]); 
              
              std::vector<double> wf0_node(nb_nodes), wf1_node(nb_nodes), wf2_node(nb_nodes), wf3_node(nb_nodes), wf4_node(nb_nodes);
              for (int j=0; j<nb_nodes; j++)
                 {
                    props.properties(p[j],T[j],Y[j], 0.0);  // fluid_mc
                    wf0_node[j] = props.wf(0);///   wt of melt(l)/ wt of magma;  wt of melt(l) = wt of melt
                    wf1_node[j] = props.wf(1);///  wt of h2O(l)/ wt of magma
                    wf2_node[j] = props.wf(2);///  wt of CO2(l)/ wt of magma
                    wf3_node[j] = props.wf(3);///  wt of h2O(g)/ wt of magma
                    wf4_node[j] = props.wf(4);///  wt of CO2(g)/ wt of magma
                 }                                   
                 interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], wf0_node, wf0_[i]);
                 interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], wf1_node, wf1_[i]);
                 interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], wf2_node, wf2_[i]);
                 interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], wf3_node, wf3_[i]);
                 interpolate(*mesh_.elements()[el_[i]], x_[i], y_[i], wf4_node, wf4_[i]);
           }
        }
        write_comp();
     }
              
        
     
       


    void write_trajectory()
    {
       std::string s = double_to_string_trim(time::get().t(), 2);
       for (int j=0; j<root_.size(); j++)
       {
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/x/" + s, x_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/y/" + s, y_);
       }
    }
    
    void write_comp()
    {
       std::string s = double_to_string_trim(time::get().t(), 2);
       for (int j=0; j<root_.size(); j++)
       {
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/p/" + s, p_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/T/" + s, T_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/Y/" + s, Y_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/wf_melt/" + s, wf0_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/wf_H2O_l/" + s, wf1_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/wf_CO2_l/" + s, wf2_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/wf_H2O_g/" + s, wf3_);
          write_binary_double_column("lagrangian/uniform/" + root_[j] + "/wf_CO2_g/" + s, wf4_);     
       }  
    }




     private:     
     read_setup& setup_;
     int nb_comp_;
     double dt_;
     Mesh<dim>& mesh_; 
     read_geom& geom_;
     std::vector<double> x_, y_;
     std::vector<int> el_; 
     std::vector<bool> found_el_;
     std::vector<double> p_, T_, Y_;
     std::vector<double> wf0_, wf1_, wf2_, wf3_, wf4_;
     std::vector<std::string> root_;

  }; 




}
#endif
