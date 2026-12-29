!> The part of the module mpi_f08 that VS3DT uses, on top of the C interface of Microsoft MPI (msmpi.dll),
!! which has no mpi_f08 of its own. Only for Windows: elsewhere the MPI library brings the module.
!! The numbers below are the handles of mpi.h of Microsoft MPI.
module mpi_f08
  use iso_c_binding
  implicit none
  private
  type, bind(C), public :: MPI_Comm;     integer(c_int) :: MPI_VAL = 0; end type
  type, bind(C), public :: MPI_Datatype; integer(c_int) :: MPI_VAL = 0; end type
  type, bind(C), public :: MPI_Op;       integer(c_int) :: MPI_VAL = 0; end type
  type, bind(C), public :: MPI_Request;  integer(c_int) :: MPI_VAL = 0; end type
  type, public :: MPI_Ignore; integer :: k = 1; end type
  type(MPI_Comm), parameter, public :: MPI_COMM_WORLD = MPI_Comm(int(z'44000000', c_int))
  type(MPI_Datatype), parameter, public :: MPI_DOUBLE_PRECISION = MPI_Datatype(int(z'4c00080b', c_int))  ! MPI_DOUBLE of C
  type(MPI_Datatype), parameter, public :: MPI_INTEGER = MPI_Datatype(int(z'4c000405', c_int))           ! MPI_INT of C
  type(MPI_Op), parameter, public :: MPI_MAX = MPI_Op(int(z'58000001', c_int)), MPI_SUM = MPI_Op(int(z'58000003', c_int))
  type(MPI_Ignore), parameter, public :: MPI_STATUS_IGNORE = MPI_Ignore(), MPI_STATUSES_IGNORE = MPI_Ignore()
  integer, parameter, public :: MPI_THREAD_FUNNELED = 1
  public :: MPI_Init_thread, MPI_Finalize, MPI_Abort, MPI_Barrier, MPI_Comm_rank, MPI_Comm_size, MPI_Comm_split, MPI_Wtime
  public :: MPI_Irecv, MPI_Isend, MPI_Recv, MPI_Send, MPI_Waitall, MPI_Allreduce, MPI_Exscan
  interface
    integer(c_int) function c_init(argc, argv, need, got) bind(C, name='MPI_Init_thread')
      import; type(c_ptr), value :: argc, argv; integer(c_int), value :: need; integer(c_int) :: got
    end function
    integer(c_int) function c_finalize() bind(C, name='MPI_Finalize')
      import
    end function
    integer(c_int) function c_abort(comm, code) bind(C, name='MPI_Abort')
      import; integer(c_int), value :: comm, code
    end function
    integer(c_int) function c_barrier(comm) bind(C, name='MPI_Barrier')
      import; integer(c_int), value :: comm
    end function
    integer(c_int) function c_rank(comm, n) bind(C, name='MPI_Comm_rank')
      import; integer(c_int), value :: comm; integer(c_int) :: n
    end function
    integer(c_int) function c_size_(comm, n) bind(C, name='MPI_Comm_size')
      import; integer(c_int), value :: comm; integer(c_int) :: n
    end function
    integer(c_int) function c_split(comm, color, key, new) bind(C, name='MPI_Comm_split')
      import; integer(c_int), value :: comm, color, key; integer(c_int) :: new
    end function
    real(c_double) function c_wtime() bind(C, name='MPI_Wtime')
      import
    end function
    integer(c_int) function c_irecv(buf, n, t, from, tag, comm, q) bind(C, name='MPI_Irecv')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
      type(*) :: buf(*)
      integer(c_int), value :: n, t, from, tag, comm; integer(c_int) :: q
    end function
    integer(c_int) function c_isend(buf, n, t, to, tag, comm, q) bind(C, name='MPI_Isend')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
      type(*) :: buf(*)
      integer(c_int), value :: n, t, to, tag, comm; integer(c_int) :: q
    end function
    integer(c_int) function c_recv(buf, n, t, from, tag, comm, status) bind(C, name='MPI_Recv')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
      type(*) :: buf(*)
      integer(c_int), value :: n, t, from, tag, comm; integer(c_intptr_t), value :: status
    end function
    integer(c_int) function c_send(buf, n, t, to, tag, comm) bind(C, name='MPI_Send')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
      type(*) :: buf(*)
      integer(c_int), value :: n, t, to, tag, comm
    end function
    integer(c_int) function c_waitall(n, q, status) bind(C, name='MPI_Waitall')
      import; integer(c_int), value :: n; type(MPI_Request) :: q(*); integer(c_intptr_t), value :: status
    end function
    integer(c_int) function c_allreduce(a, b, n, t, op, comm) bind(C, name='MPI_Allreduce')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: a, b
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: a, b
      type(*) :: a(*), b(*)
      integer(c_int), value :: n, t, op, comm
    end function
    integer(c_int) function c_exscan(a, b, n, t, op, comm) bind(C, name='MPI_Exscan')
      import
      !GCC$ ATTRIBUTES NO_ARG_CHECK :: a, b
      !DIR$ ATTRIBUTES NO_ARG_CHECK :: a, b
      type(*) :: a(*), b(*)
      integer(c_int), value :: n, t, op, comm
    end function
  end interface
contains
  ! A failed call ends the program inside the library (MPI_ERRORS_ARE_FATAL is the default), so the codes are not looked at.
  subroutine MPI_Init_thread(need, got)
    integer, intent(in) :: need
    integer, intent(out) :: got
    integer(c_int) :: e
    e = c_init(c_null_ptr, c_null_ptr, need, got)
  end subroutine
  subroutine MPI_Finalize()
    integer(c_int) :: e
    e = c_finalize()
  end subroutine
  subroutine MPI_Abort(comm, code)
    type(MPI_Comm), intent(in) :: comm
    integer, intent(in) :: code
    integer(c_int) :: e
    e = c_abort(comm%MPI_VAL, code)
  end subroutine
  subroutine MPI_Barrier(comm)
    type(MPI_Comm), intent(in) :: comm
    integer(c_int) :: e
    e = c_barrier(comm%MPI_VAL)
  end subroutine
  subroutine MPI_Comm_rank(comm, n)
    type(MPI_Comm), intent(in) :: comm
    integer, intent(out) :: n
    integer(c_int) :: e
    e = c_rank(comm%MPI_VAL, n)
  end subroutine
  subroutine MPI_Comm_size(comm, n)
    type(MPI_Comm), intent(in) :: comm
    integer, intent(out) :: n
    integer(c_int) :: e
    e = c_size_(comm%MPI_VAL, n)
  end subroutine
  subroutine MPI_Comm_split(comm, color, key, new)
    type(MPI_Comm), intent(in) :: comm
    integer, intent(in) :: color, key
    type(MPI_Comm), intent(out) :: new
    integer(c_int) :: e
    e = c_split(comm%MPI_VAL, color, key, new%MPI_VAL)
  end subroutine
  real(c_double) function MPI_Wtime()
    MPI_Wtime = c_wtime()
  end function
  subroutine MPI_Irecv(buf, n, t, from, tag, comm, q)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
    type(*) :: buf(*)
    integer, intent(in) :: n, from, tag
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Comm), intent(in) :: comm
    type(MPI_Request), intent(out) :: q
    integer(c_int) :: e
    e = c_irecv(buf, n, t%MPI_VAL, from, tag, comm%MPI_VAL, q%MPI_VAL)
  end subroutine
  subroutine MPI_Isend(buf, n, t, to, tag, comm, q)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
    type(*) :: buf(*)
    integer, intent(in) :: n, to, tag
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Comm), intent(in) :: comm
    type(MPI_Request), intent(out) :: q
    integer(c_int) :: e
    e = c_isend(buf, n, t%MPI_VAL, to, tag, comm%MPI_VAL, q%MPI_VAL)
  end subroutine
  subroutine MPI_Recv(buf, n, t, from, tag, comm, status)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
    type(*) :: buf(*)
    integer, intent(in) :: n, from, tag
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Comm), intent(in) :: comm
    type(MPI_Ignore), intent(in) :: status
    integer(c_int) :: e
    e = c_recv(buf, n, t%MPI_VAL, from, tag, comm%MPI_VAL, int(status%k, c_intptr_t))
  end subroutine
  subroutine MPI_Send(buf, n, t, to, tag, comm)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: buf
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: buf
    type(*) :: buf(*)
    integer, intent(in) :: n, to, tag
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Comm), intent(in) :: comm
    integer(c_int) :: e
    e = c_send(buf, n, t%MPI_VAL, to, tag, comm%MPI_VAL)
  end subroutine
  subroutine MPI_Waitall(n, q, status)
    integer, intent(in) :: n
    type(MPI_Request), intent(inout) :: q(*)
    type(MPI_Ignore), intent(in) :: status
    integer(c_int) :: e
    e = c_waitall(n, q, int(status%k, c_intptr_t))
  end subroutine
  subroutine MPI_Allreduce(a, b, n, t, op, comm)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: a, b
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: a, b
    type(*) :: a(*), b(*)
    integer, intent(in) :: n
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Op), intent(in) :: op
    type(MPI_Comm), intent(in) :: comm
    integer(c_int) :: e
    e = c_allreduce(a, b, n, t%MPI_VAL, op%MPI_VAL, comm%MPI_VAL)
  end subroutine
  subroutine MPI_Exscan(a, b, n, t, op, comm)
    !GCC$ ATTRIBUTES NO_ARG_CHECK :: a, b
    !DIR$ ATTRIBUTES NO_ARG_CHECK :: a, b
    type(*) :: a(*), b(*)
    integer, intent(in) :: n
    type(MPI_Datatype), intent(in) :: t
    type(MPI_Op), intent(in) :: op
    type(MPI_Comm), intent(in) :: comm
    integer(c_int) :: e
    e = c_exscan(a, b, n, t%MPI_VAL, op%MPI_VAL, comm%MPI_VAL)
  end subroutine
end module
