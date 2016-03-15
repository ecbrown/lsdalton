module wannier_settings

use precision

use wannier_types, only: wannier_config, bravais_lattice

private

public :: wannier_read_dalton_input, wanniertypes_set_default

contains

!> @brief Setup default
!> @param wannier Contains data relevant for wannier scf calculations.
!> @author KRL
!> @date 2015
subroutine wanniertypes_set_default(wannier)
  implicit none
  type(wannier_config), intent(inout) :: wannier
  wannier%do_wannier_scf = .false.
  wannier%setup_bravais_lattice = .false.
  wannier%fmm_lmax = 15  ! TODO
  wannier%nf_cutoff = 5  ! TODO 6
  wannier%screening_thr = 1.0e-14_realk
  wannier%ao_cutoff = 2
  wannier%orthpot_strength = 1e4_realk
  wannier%debug= .false.
  wannier%n_bvk = [-1, -1, -1]  ! 
end subroutine wanniertypes_set_default

!> @brief Read dalton input file. All keywords under **WANNIER
!> @param wannier_config Parameters relevant to wannier scf.
!> @param keyword Last word read from file
!> @param lupri Logical unit dalton input.
!> @param lupri Logical print unit.
!> @author KRL
!> @date 2015
subroutine wannier_read_dalton_input(wannier, keyword, lucmd, lupri)
	implicit none

   type(wannier_config), intent(inout) :: wannier
   integer, intent(in) :: lucmd, lupri
   character(len = 70), intent(inout) :: keyword 

   character(len = 1) :: prompt
   character(len = 7), dimension(1:8) :: kwordtable
   integer :: filestatus

 	kwordtable = [ &
		& '.MAX_MU', &
		& '.FMM_TH', &
		& '.AO_CUT', &
		& '.SCREEN', &
		& '.ORTHPO', &
		& '.N_BVK_',&
		& '.NF_CUT',&
		& '.DEBUG_'&
		& ]

   do 
      read(lucmd,'(A70)', iostat = filestatus) keyword
      if (filestatus > 0) call lsquit('Error reading lucmd', lupri)
      if ((filestatus < 0)) exit

      prompt = keyword(1:1)
      if ( (prompt == '#') .or. (prompt == '!') ) cycle
      if (prompt == '*') exit

      if (prompt == '.') then
			if (any(kwordtable == keyword(1:7))) then
				select case (keyword)
					!! .AO_CUTOFF
            	case('.N_BVK_')
            		read(lucmd, *) wannier%n_bvk
            	case('.ORTHPOT_STRENGTH')
            		read(lucmd, *) wannier%orthpot_strength
            	case('.AO_CUTOFF')
            		read(lucmd, *) wannier%ao_cutoff
					case('.NF_CUTOFF')
            		read(lucmd, *) wannier%nf_cutoff
					! .FMMTHR
            	!case('.FMMTHR')
					!	read(lucmd,*) wannier%fmm_thresh
					! .MAX_MULTIPOLE_MOMENT
            	case('.SCREENING_THRESHOLD')
						read(lucmd,*) wannier%screening_thr
            	case('.MAX_MULTIPOLE_MOMENT')
						read(lucmd,*) wannier%fmm_lmax
            	case('.DEBUG_MODE')
						wannier%debug = .true.
					case default
              		write(lupri,'(/,3A,/)') ' Keyword "', keyword, &
							& '" is not yet implemented for **WANNIER.'
				end select
			else
				write(lupri,'(/,3A,/)') ' Keyword "',keyword, &
            	& '" not recognized.'
				call lsquit('Illegal keyword for **WANNIER.', lupri)
			endif
		endif
	enddo
   
	! 0 along nonperiodic directions
	wannier%nf_cutoff(wannier%blat%dims+1:3) = 0

   call report_after_wannier_read_dalton_input(wannier, lupri)

end subroutine

!> \brief Print relevant settings to lupri. 
!> \param lupri Logical print unit.
!> \param wannier Parameters relevant for Wannier SCF calculations 
!> \date 2015
!> \author KRL
subroutine report_after_wannier_read_dalton_input(wannier, lupri)

!	use ls_util, only: lsheader

   type(wannier_config), intent(in) :: wannier
   integer, intent(in) :: lupri

!   call lsheader(lupri, 'Processing input for A Priori Wannier Functions')
	!write(lupri, *) &
   !   & 'ao_basis, number of layers:', wannier%ao_basis%layers
	!write(lupri, *) &
   !   & 'FMM threshold:', wannier%fmm_thresh
	write(lupri, *) &
      & ''

	!call citations

end subroutine

end module
