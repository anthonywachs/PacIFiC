/**
# Coupling interface for Grains3D and Basilisk 
*/

#include "GrainsBuilderFactory.hh"
#include "InterfaceGrains3DBasilisk.h"
#include "Exec.hh"
#include <iostream>
#include <cstring>
#include <string>

#ifdef __cplusplus
extern "C" {
#endif
  
  static GrainsCoupledWithFluid* grains = NULL;

  
  void Init_Grains ( char const* inputfile, 
  	double fluid_rho, const bool b_restart,
	const bool b_fluidcorrectedacc ) 
  {
    string simulation_file( inputfile );
    
    ReaderXML::initialize();
        
    string simulation_file_exe = GrainsBuilderFactory::init( simulation_file, 
    	0, 1 );
  
    DOMElement* rootNode = ReaderXML::getRoot( simulation_file_exe );
    
    grains = GrainsBuilderFactory::createCoupledWithFluid( rootNode, 
    	fluid_rho );
    if ( b_restart ) grains->setReloadSame();
    grains->do_before_time_stepping( rootNode );
    ReaderXML::terminate();
    
    // REPLACED_EXEC_SCRIPTS
    
    // string cmd = "/bin/rm " + simulation_file_exe;
    // GrainsExec::m_return_syscmd = system( cmd.c_str() );
    
    std::error_code ec;
    const bool removed = std::filesystem::remove( 
    	std::filesystem::path(simulation_file_exe), ec);
    
    if ( b_fluidcorrectedacc )
      grains->setFluidCorrectedAcceleration( b_fluidcorrectedacc ); 
         
    cout << "Construction of Grains completed" << endl;
  }




  void Simu_Grains( const double dt_fluid ) 
  {
    grains->Simulation( dt_fluid );	
  }

 
 
  
  char* GrainsToBasilisk( int* pstrsize )
  {
    // We use the interface function of PeliGRIFF
    istringstream iss;
    grains->GrainsToFluid2( iss );

    // We remove the formatting and separate each entry by " "
    string buff;
    *pstrsize = int(iss.str().size()) + 1;    
    char* pstr = new char [*pstrsize];
    int pos = 0;
    while ( iss >> buff )
    {
      std::strcpy( &pstr[pos], buff.c_str() );
      pos += int(buff.size());
      std::strcpy( &pstr[pos], " " ); 
      pos += 1;     
    }    
    
    // Return the pointer to the char
    return pstr;
  } 




  void SaveResults_Grains( bool writeSyncWithFluid ) 
  {
    static unsigned int ppcounter = 0;
    string premess = "      ";
    if ( !ppcounter ) 
      grains->InitialPostProcessing( 6, writeSyncWithFluid, premess );
    else
      grains->doPostProcessing( 6, writeSyncWithFluid, premess );
    ++ppcounter; 
  }
  
  
  
    
  void SetParaviewPostProcessingTranslationVector( 
      	const double tvx, const double tvy, const double tvz )
  {
    grains->setParaviewPostProcessingTranslationVector( tvx, tvy, tvz );
  }




  void checkParaviewPostProcessing_Grains( char* solid_resDir )
  {    
    grains->checkParaviewPostProcessing( "grains", solid_resDir, true );
  }



  
  void UpdateVelocityGrains( double** arrayv, const int m ) 
  {
    // Transfer into a vector< vector<double> >
    vector<double> buf( 6, 0.);
    vector< vector<double> > vecv( m, buf );
    for (size_t i=0;i<size_t(m);++i)
      for (size_t j=0;j<6;++j)
        vecv[i][j] = arrayv[i][j];

    grains->updateParticlesVelocity( vecv, false );
  }
  
  
  
    
  void UpdateHydroFTGrains( double** arrayft, const int m ) 
  {
    // Transfer into a vector< vector<double> >
    vector<double> buf( 6, 0.);
    vector< vector<double> > vecft( m, buf );
    for (size_t i=0;i<size_t(m);++i)
      for (size_t j=0;j<6;++j)
        vecft[i][j] = arrayft[i][j];

    grains->updateParticlesHydroFT( &vecft );
  }



  
  void SetInitialCycleNumber( int cycle0 ) 
  {
    grains->setInitialCycleNumber( cycle0 );
  }



  
  void SetInitialTime( double tinit ) 
  {
    grains->setInitialTime( tinit );
  } 
  
  
  
     
  void NumberOfRigidBodiesInBasilisk( size_t* nparticles, size_t* nobstacles )
  {
    grains->numberOfRBToFluid( nparticles, nobstacles );
  }
  
  
  
  
  void NumberOfReferenceRigidBodiesInBasilisk( size_t* nrefRB )
  {
    grains->numberOfReferenceRBToFluid( nrefRB );
  }



  
  char* GrainsToBasiliskReference( int* pstrsize )
  {
    // We use the interface function of PeliGRIFF
    istringstream iss;
    grains->GrainsToFluidReference( iss );

    // We remove the formatting and separate each entry by " "
    string buff;
    *pstrsize = int(iss.str().size()) + 1;    
    char* pstr = new char [*pstrsize];
    int pos = 0;
    while ( iss >> buff )
    {
      std::strcpy( &pstr[pos], buff.c_str() );
      pos += int(buff.size());
      std::strcpy( &pstr[pos], " " ); 
      pos += 1;     
    }    
    
    // Return the pointer to the char
    return pstr;
  }  
      
#ifdef __cplusplus
}
#endif
