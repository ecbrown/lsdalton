module wannier_types

use precision
implicit none

!> @brief Information about the periodic lattice. 
!> @author Karl Leikanger
!> @dat 2015
!> @var dims Number of dimensions that are periodic.
!> @var lvec Columns are primitive vectors.
!> @var dim_is_periodic Along which lattice vec(s) is the lattice periodic.
type, public :: bravais_lattice !rspace_lat_info_t
   integer :: dims
   logical :: dim_is_periodic(1:3) !is_active
   real(realk) :: lvec(1:3, 1:3) !avec 
end type

!> @brief Main derived type part of the configurationType initialized in the 
!> start of a simulation as config%wannier_config.
!> @author Karl Leikanger
!> @date 2015
!> @var do_wannier_scf Calc. a-priori wannier funcitons?
!> @var setup_bravais_lattice  Read bravais lattice from .mol - file.
!> @var blat The definition of the bravais lattice.
!> @var fmm_lmax Input with keyword .MAX_MULTIPOLE_MOMENT .
!> @var nf_cutoff Nearfield cutoff.
!> @var ao_cutoff Basis expanded in au_cutoff layers.
!> @var orthpot_strength The strength of the orthog. pot. (lambda)
!> @var debug Print debug info 
type, public :: wannier_config
   logical :: do_wannier_scf
   logical :: setup_bravais_lattice
   type(bravais_lattice) :: blat 
   integer :: nf_cutoff(3)
   integer :: fmm_lmax
   real(realk) :: screening_thr
   integer :: ao_cutoff
   real(realk) :: orthpot_strength
   logical :: debug
   integer, dimension(3) :: n_bvk
end type

end module
