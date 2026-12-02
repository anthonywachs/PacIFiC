/** 
# Interface functions for Grains/Basilisk
*/

#ifndef _INTERFACEGRAINS3DBASILISK_H_ 
#define _INTERFACEGRAINS3DBASILISK_H_ 

#ifdef __cplusplus
extern "C" {
#endif

  void Init_Grains ( char const* inputfile,
  	double fluid_rho, const bool b_restart,
	const bool b_fluidcorrectedacc );
  
  void Simu_Grains( const double dt_fluid );
  
  char* GrainsToBasilisk( int* pstrsize );

  void SetInitialTime( double tinit );

  void SaveResults_Grains( bool writeSyncWithFluid );
  
  void SetParaviewPostProcessingTranslationVector( 
      	const double tvx, const double tvy, const double tvz );

  void checkParaviewPostProcessing_Grains( char* solid_resDir );

  void UpdateVelocityGrains( double** arrayv, const int m );
  
  void UpdateHydroFTGrains( double** arrayft, const int m );  
  
  void SetInitialCycleNumber( int cycle0 );
  
  void NumberOfRigidBodiesInBasilisk( size_t* nparticles, size_t* nobstacles );
  
  void NumberOfReferenceRigidBodiesInBasilisk( size_t* nrefRB );
  
  char* GrainsToBasiliskReference( int* pstrsize );    

#ifdef __cplusplus
}
#endif

#endif
