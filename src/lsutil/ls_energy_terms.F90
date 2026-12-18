! Copyright (C) 2026 Eric C. Brown
!> @file
!> Terms of the Hartree-Fock or Kohn-Sham energy as the Fock builder assembles them.
!>
!> di_get_fock_LSDALTON records the terms of each single-density energy evaluation; scf_stats_end_print freezes the
!> record that belongs to the final energy of a finished SCF. A reader (the AIM exporter) takes the frozen record,
!> never the live one, so a later Fock build or a post-SCF energy (excited-state gradient, DEC) cannot replace it.
!> The module only stores numbers: it reads no input and changes no energy.
!>
!> The terms add up to the energy exactly as the Fock builder adds them:
!>   total = nuclear_repulsion + one_electron + two_electron + exchange_correlation + dispersion
!>         + admm_exchange_correction + pcm_polarization + frame_embedding
!> A record whose terms do not add up to its total is never frozen; no term is ever derived as a remainder.
module ls_energy_terms
  use precision, only: realk
  implicit none
  private

  integer, parameter, public :: ET_NTERMS = 9
  integer, parameter, public :: ET_TOTAL = 1, ET_NUCLEAR_REPULSION = 2, ET_ONE_ELECTRON = 3, ET_TWO_ELECTRON = 4
  integer, parameter, public :: ET_XC = 5, ET_DISPERSION = 6, ET_ADMM = 7, ET_PCM = 8, ET_FRAME = 9

  !> Names of the terms, in the order of the record. Each name is shorter than 32 characters (AIM-H5 limit).
  character(len=24), parameter, public :: ET_NAMES(ET_NTERMS) = [character(len=24) :: &
       'total', 'nuclear_repulsion', 'one_electron', 'two_electron', 'exchange_correlation', &
       'dispersion', 'admm_exchange_correction', 'pcm_polarization', 'frame_embedding']

  !> The identity the terms obey, as written to the WFX and AIM-H5 energy-term manifest.
  character(len=*), parameter, public :: ET_IDENTITY = 'total = nuclear_repulsion + one_electron + two_electron' // &
       ' + exchange_correlation + dispersion + admm_exchange_correction + pcm_polarization + frame_embedding'

  !> Relative tolerance (scaled by max(1, |E|)) for: the terms adding up to the total, and the live record being
  !> the evaluation of the final printed energy.
  real(realk), parameter, public :: ET_TOLERANCE = 1.0E-9_realk

  real(realk), save :: live(ET_NTERMS) = 0.0_realk
  logical, save :: live_valid = .false.
  real(realk), save :: frozen(ET_NTERMS) = 0.0_realk
  logical, save :: frozen_valid = .false.
  real(realk), save :: scf_energy = 0.0_realk
  logical, save :: scf_energy_known = .false.
  logical, save :: scf_converged = .false.
  real(realk), save :: scf_potnuc = 0.0_realk

  public :: et_record, et_freeze, et_get_frozen

contains

  !> Store the terms of the evaluation just finished. total is the energy the Fock builder returns.
  !> The record is valid only if the terms add up to it.
  subroutine et_record(total, nuclear_repulsion, one_electron, two_electron, exchange_correlation, &
       & dispersion, admm_correction, pcm_polarization, frame_embedding)
    real(realk), intent(in) :: total, nuclear_repulsion, one_electron, two_electron, exchange_correlation
    real(realk), intent(in) :: dispersion, admm_correction, pcm_polarization, frame_embedding
    real(realk) :: s
    live(ET_TOTAL) = total
    live(ET_NUCLEAR_REPULSION) = nuclear_repulsion
    live(ET_ONE_ELECTRON) = one_electron
    live(ET_TWO_ELECTRON) = two_electron
    live(ET_XC) = exchange_correlation
    live(ET_DISPERSION) = dispersion
    live(ET_ADMM) = admm_correction
    live(ET_PCM) = pcm_polarization
    live(ET_FRAME) = frame_embedding
    s = nuclear_repulsion + one_electron + two_electron + exchange_correlation + dispersion &
         & + admm_correction + pcm_polarization + frame_embedding
    live_valid = abs(s - total) <= ET_TOLERANCE * max(1.0_realk, abs(total))
  end subroutine et_record

  !> Called with the final energy of a finished SCF. The reported energy is always kept; the terms are frozen
  !> with it only when the live record is a valid evaluation of that same energy.
  subroutine et_freeze(final_energy, converged)
    real(realk), intent(in) :: final_energy
    logical, intent(in) :: converged
    scf_energy = final_energy
    scf_energy_known = .true.
    scf_converged = converged
    ! The nuclear repulsion of the last evaluation identifies the geometry of this SCF.
    scf_potnuc = live(ET_NUCLEAR_REPULSION)
    frozen_valid = .false.
    if (live_valid) then
       if (abs(live(ET_TOTAL) - final_energy) <= ET_TOLERANCE * max(1.0_realk, abs(final_energy))) then
          frozen = live
          frozen_valid = .true.
       end if
    end if
  end subroutine et_freeze

  !> .true. when the terms of the final SCF energy are available (terms is then filled). known is true when an
  !> SCF has finished at all; reported is its final energy, converged says whether it met its criterion and
  !> potnuc is the nuclear repulsion of its last evaluation (it identifies the geometry).
  logical function et_get_frozen(terms, reported, known, converged, potnuc)
    real(realk), intent(out) :: terms(ET_NTERMS), reported, potnuc
    logical, intent(out) :: known, converged
    terms = frozen
    reported = scf_energy
    known = scf_energy_known
    converged = scf_converged
    potnuc = scf_potnuc
    et_get_frozen = frozen_valid
  end function et_get_frozen

end module ls_energy_terms
