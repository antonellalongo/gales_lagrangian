#ifndef READ_GEOM_HPP
#define READ_GEOM_HPP


#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>

#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/trim.hpp>



namespace GALES{



  class read_geom
  {      
   
   public:
   
   
    
   read_geom()                
   {
      read_data();
      set_vars();
   }    
      

    
    //-------------------------------------------------------------------------------------------------------------------------------------        
    /// Deleting the copy and move constructors - no duplication/transfer in anyway
    read_geom(const read_geom&) = delete;               //copy constructor
    read_geom& operator=(const read_geom&) = delete;    //copy assignment operator
    read_geom(read_geom&&) = delete;                    //move constructor  
    read_geom& operator=(read_geom&&) = delete;         //move assignment operator 
    //-------------------------------------------------------------------------------------------------------------------------------------
    
    
    
    /// This function reads data from "geom.txt" file and put it in a map<string, string>
    void read_data()
    {  
      std::ifstream file("geom.txt");
      if(!file.is_open())
      {
         Error("unable to open and read  'geom.txt'");
      }
      if(file.is_open())
      {
        std::string s;
        std::vector<std::string> split_result;
        while(getline(file, s))
        { 
          boost::trim(s);       
          if(!s.empty())
          {
               boost::split(split_result, s, boost::is_any_of(" "), boost::token_compress_on);
               data_[split_result[0]] = split_result[1];
          }          
       }
       file.close();       
     }
   }      








  
   /// This function reads data from the map and assigns variables of this class. Data type conversion is done by stoi and stod functions.
   void set_vars()
   {
   
     for(auto s : data_)
     {
       if (s.first == "uch")
          if(s.second == "T" || s.second == "True" || s.second == "TRUE" || s.second == "t"  || s.second == "true")      uch_ = true;
       if (s.first == "min_uch_x")            min_uch_x_ = stod(s.second);
       if (s.first == "max_uch_x")            max_uch_x_ = stod(s.second);
       if (s.first == "min_uch_y")            min_uch_y_ = stod(s.second);
       if (s.first == "max_uch_y")            max_uch_y_ = stod(s.second);
       if (s.first == "dx_uch")               dx_uch_ = stod(s.second);
       if (s.first == "dy_uch")               dy_uch_ = stod(s.second);
       
       if (s.first == "lch")
          if(s.second == "T" || s.second == "True" || s.second == "TRUE" || s.second == "t"  || s.second == "true")      lch_ = true;
       if (s.first == "min_lch_x")            min_lch_x_ = stod(s.second);
       if (s.first == "max_lch_x")            max_lch_x_ = stod(s.second);
       if (s.first == "min_lch_y")            min_lch_y_ = stod(s.second);
       if (s.first == "max_lch_y")            max_lch_y_ = stod(s.second);
       if (s.first == "dx_lch")               dx_lch_ = stod(s.second);
       if (s.first == "dy_lch")               dy_lch_ = stod(s.second);
       
       if (s.first == "cond")
          if(s.second == "T" || s.second == "True" || s.second == "TRUE" || s.second == "t"  || s.second == "true")      cond_ = true;
       if (s.first == "min_cond_x")            min_cond_x_ = stod(s.second);
       if (s.first == "max_cond_x")            max_cond_x_ = stod(s.second);
       if (s.first == "min_cond_y")            min_cond_y_ = stod(s.second);
       if (s.first == "max_cond_y")            max_cond_y_ = stod(s.second);
       if (s.first == "dx_cond")               dx_cond_ = stod(s.second);
       if (s.first == "dy_cond")               dy_cond_ = stod(s.second);       
     }
   }  


         std::vector<point<2>> uch()
        {
           std::vector<point<2>> p;
           for (int ix = 0; ix<(max_uch_x_-min_uch_x_)/dx_uch_; ix++)
           for (int iy = 0; iy<(max_uch_y_-min_uch_y_)/dy_uch_; iy++)
           {
              double x = min_uch_x_ + ix*dx_uch_;
              double y = min_uch_y_ + iy*dy_uch_;
              p.push_back(point<2>(x, y));
           }
           return p;
        }
        
        std::vector<point<2>> lch()
        {
           std::vector<point<2>> p;
           for (int ix = 0; ix<(max_lch_x_-min_lch_x_)/dx_lch_; ix++)
           for (int iy = 0; iy<(max_lch_y_-min_lch_y_)/dy_lch_; iy++)
           {
              double x = min_lch_x_ + ix*dx_lch_;
              double y = min_lch_y_ + iy*dy_lch_;
              p.push_back(point<2>(x, y));
           }
           return p;
        }
     
        std::vector<point<2>> cond()
        {
           std::vector<point<2>> p;
           for (int ix = 0; ix<(max_cond_x_-min_cond_x_)/dx_cond_; ix++)
           for (int iy = 0; iy<(max_cond_y_-min_cond_y_)/dy_cond_; iy++)
           {
              double x = min_cond_x_ + ix*dx_cond_;
              double y = min_cond_y_ + iy*dy_cond_;
              p.push_back(point<2>(x, y));
           }
           return p;
        }
 
 
 

    auto do_uch(){return uch_;}
    auto do_lch(){return lch_;}
    auto do_cond(){return cond_;}



    private:
 
    //----------------- class member variables -------------------------------------  
    /// this is map of data
    std::map<std::string, std::string> data_;

    bool lch_ = false;
    double min_lch_x_;
    double max_lch_x_;
    double min_lch_y_;
    double max_lch_y_;
    double dx_lch_;
    double dy_lch_;
        
    bool uch_ = false;
    double min_uch_x_;
    double max_uch_x_;
    double min_uch_y_;
    double max_uch_y_;
    double dx_uch_;
    double dy_uch_;
      
    bool cond_ = false;    
    double min_cond_x_;
    double max_cond_x_;
    double min_cond_y_;
    double max_cond_y_;
    double dx_cond_;
    double dy_cond_;


  };


}


#endif

