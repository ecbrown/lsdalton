module logging
  use, intrinsic :: iso_c_binding, only: c_funptr, c_char, c_int, c_f_procpointer

  implicit none

  private

  abstract interface
     subroutine writer_template(message, level)
       import
       character(kind=c_char, len=1), intent(in) :: message(*)
       integer(c_int), intent(in), value :: level
     end subroutine
  end interface

  procedure(writer_template), pointer, save :: writer
  logical, save :: is_initialized = .false.

  public logger_init
  public logger_write

contains

  subroutine logger_init(w)
    type(c_funptr), intent(in), value :: w

    call c_f_procpointer(w, writer)
    is_initialized = .true.
  end subroutine

  subroutine logger_write(message, level)
    use ls_string, only: fstring_to_carray

    character(len=*), intent(in) :: message
    integer, intent(in) :: level

    if (is_initialized) then
       call writer(fstring_to_carray(message), int(level, kind=c_int))
    else
       call lsquit('Logging functionality not initialized!', -1)
    end if
  end subroutine

end module

subroutine log_debug(message)
  use logging, only: logger_write
  implicit none
  character(len=*), intent(in) :: message

  call logger_write(message, 10)
end subroutine

subroutine log_info(message)
  use logging, only: logger_write
  implicit none
  character(len=*), intent(in) :: message

  call logger_write(message, 20)
end subroutine

subroutine log_warning(message)
  use logging, only: logger_write
  implicit none
  character(len=*), intent(in) :: message

  call logger_write(message, 30)
end subroutine

subroutine log_error(message)
  use logging, only: logger_write
  implicit none
  character(len=*), intent(in) :: message

  print *, "message is ", message
  call logger_write(message, 40)
end subroutine

subroutine log_critical(message)
  use logging, only: logger_write
  implicit none
  character(len=*), intent(in) :: message

  call logger_write(message, 50)
end subroutine
