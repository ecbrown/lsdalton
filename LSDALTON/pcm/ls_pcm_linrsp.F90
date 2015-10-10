!> @file
!> LSDALTON-side interface routines for the Polarizable Continuum Model
module ls_pcm_linrsp

use iso_c_binding
use typedeftype, only: lssetting
use ls_pcm_config, only: pcmtype, PCM, pcm_global, context_
use ls_pcm_precision
use pcmsolver

implicit none

public ls_pcm_OITasc_mep

private

contains

!> \brief calculates PCM explicit contribution to sigma vector
!> \author R. Di Remigio
!> \date 2015
!> \param Gpcm the PCM contribution
!> \param Bmat the one-index transformed density matrix
!>
!> We have an implicit and an explicit PCM contribution
!> to the sigma vector. The implicit contribution comes
!> from the contraction of the unperturbed apparent surface charge
!> (ASC) with the one-index transformed (OIT) molecular
!> electrostic potential (MEP). This is implicit as it amounts
!> to one-index transform the usual Fock matrix contribution.
!> Notice that this is done automatically by LSDALTON.
!> The explicit contribution comes from the contraction of
!> the OIT-ASC with the unperturbed MEP.
!> For the explicit contribution, we might want to use
!> a nonequilibrium formulation.
subroutine ls_pcm_OITasc_mep(Gpcm, Bmat)

   use ls_pcm_integrals, only: get_electronic_mep
   use ls_pcm_config, only: pcm_config
   use integralinterfacemod, only: II_get_ep_ab
   use matrix_module
   use lstiming, only: lstimer

   type(matrix), intent(inout) :: Gpcm
   type(matrix), intent(in)    :: Bmat

   integer(kind=regint_k)      :: irrep
   character(7) :: mep_name, asc_name
   real(c_double), allocatable :: mep(:), asc(:)
   real(kind=dp) :: ts_mep, te_mep, ts_oper, te_oper
   real(kind=dp) :: ts_asc, te_asc

   ! The totally symmetric irrep
   irrep = 0
   write(pcm_global%global_print_unit, *) ' * Start calculation of one-index transformed MEP'
   call lstimer('START ', ts_mep, te_mep, pcm_global%global_print_unit)
   ! We first get the one-index transformed MEP
   mep_name = 'OITMEP'//c_null_char
   allocate(mep(pcm_global%nr_points))
   mep = 0e0_dp
   call get_electronic_mep(int(pcm_global%nr_points, kind=regint_k),         &
                           pcm_global%tess_cent,         &
                           mep,                          &
                           Bmat,                         &
                           pcm_global%integral_settings, &
                           pcm_global%global_print_unit, &
                           pcm_global%global_error_unit)
   call pcmsolver_set_surface_function(context_, pcm_global%nr_points, mep, mep_name)
   call lstimer('OITMEP', ts_mep, te_mep, pcm_global%global_print_unit)
   write(pcm_global%global_print_unit, *) ' * Done calculation of one-index transformed MEP'

   ! And now PCMSolver calculates the ASC
   asc_name = 'OITASC'//c_null_char
   write(pcm_global%global_print_unit, *) ' * Start calculation of one-index transformed ASC'
   call lstimer('START ', ts_asc, te_asc, pcm_global%global_print_unit)
   allocate(asc(pcm_global%nr_points))
   asc = 0e0_dp
   call pcmsolver_compute_response_asc(context_, mep_name, asc_name, irrep)
   call pcmsolver_get_surface_function(context_, pcm_global%nr_points, asc, asc_name)
   call lstimer('OITASC', ts_asc, te_asc, pcm_global%global_print_unit)
   write(pcm_global%global_print_unit, *) ' * Done calculation of one-index transformed ASC'

   write(pcm_global%global_print_unit, *) ' * Start calculation of PCM contribution to linear transformation'
   call lstimer('START ', ts_oper, te_oper, pcm_global%global_print_unit)
   call II_get_ep_ab(pcm_global%global_print_unit, &
                     pcm_global%global_error_unit, &
                     pcm_global%integral_settings, &
                     Gpcm,                         &
                     int(pcm_global%nr_points, kind=regint_k), &
                     pcm_global%tess_cent,         &
                     asc)
   call lstimer('OITPCM', ts_oper, te_oper, pcm_global%global_print_unit)
   write(pcm_global%global_print_unit, *) ' * Done calculation of PCM contribution to linear transformation'

   deallocate(mep)
   deallocate(asc)

end subroutine ls_pcm_OITasc_mep

end module
