!< SELAH, L2: the memory of a stepper, on the device or on the host (#15 5.1, D6).
module selah_mem
!< SELAH, L2: the memory of a stepper, on the device or on the host (#15 5.1, D6).
!<
!< A stepper initialised with `on_device=.false.` in a device build keeps its registers and coefficients in host memory:
!< its kernels run on the host (`if(bx%on_device)`, selah_box) and no byte crosses to the device. These procedures take
!< the stepper's flag: .true. calls FUNDAL (device memory in a device build, host memory in a host build), .false.
!< allocates, copies and frees host memory. A pointer is freed by the procedure of the flag it was allocated with.
use fundal, only : dev_alloc, dev_free, dev_assign_to_device, dev_memcpy_to_device
use penf, only : I4P
use selah_kind_parameters, only : R_P

implicit none
private
public :: mem_alloc, mem_free, mem_assign, mem_copy

interface mem_alloc
   !< Allocate (registers, a coefficient vector).
   module procedure alloc_r1, alloc_r6
endinterface mem_alloc

interface mem_free
   !< Free and nullify.
   module procedure free_r1, free_r2, free_r6, free_i1, free_i2, free_i3
endinterface mem_free

interface mem_assign
   !< Allocate dst with src's bounds and copy src into it.
   module procedure assign_r1, assign_r2, assign_i1, assign_i2, assign_i3
endinterface mem_assign

interface mem_copy
   !< Copy src into the allocated dst.
   module procedure copy_r1, copy_r2, copy_i1
endinterface mem_copy

contains
   subroutine alloc_r1(on_device, fptr_dev, ubounds, ierr)
   !< A vector 1:ubounds(1).
   logical,            intent(in)  :: on_device   !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(out) :: fptr_dev(:) !< The vector.
   integer(I4P),       intent(in)  :: ubounds(1)  !< Upper bound.
   integer(I4P),       intent(out) :: ierr        !< Status.

   if (on_device) then
      call dev_alloc(fptr_dev=fptr_dev, ubounds=ubounds, ierr=ierr)
   else
      allocate(fptr_dev(1:ubounds(1)), stat=ierr)
   endif
   endsubroutine alloc_r1

   subroutine alloc_r6(on_device, fptr_dev, ubounds, lbounds, init_value, ierr)
   !< The registers lbounds:ubounds, set to init_value.
   logical,            intent(in)  :: on_device               !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(out) :: fptr_dev(:,:,:,:,:,:)   !< The registers.
   integer(I4P),       intent(in)  :: ubounds(6), lbounds(6) !< Bounds.
   real(R_P),          intent(in)  :: init_value              !< Their value.
   integer(I4P),       intent(out) :: ierr                    !< Status.

   if (on_device) then
      call dev_alloc(fptr_dev=fptr_dev, ubounds=ubounds, lbounds=lbounds, init_value=init_value, ierr=ierr)
   else
      allocate(fptr_dev(lbounds(1):ubounds(1), lbounds(2):ubounds(2), lbounds(3):ubounds(3), lbounds(4):ubounds(4), &
                        lbounds(5):ubounds(5), lbounds(6):ubounds(6)), stat=ierr)
      if (ierr == 0) fptr_dev = init_value
   endif
   endsubroutine alloc_r6

   subroutine free_r1(on_device, fptr)
   !< Free a real vector.
   logical,            intent(in)    :: on_device !< Allocated on the device (FUNDAL) or the host.
   real(R_P), pointer, intent(inout) :: fptr(:)   !< Its pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_r1

   subroutine free_r2(on_device, fptr)
   !< Free a real matrix.
   logical,            intent(in)    :: on_device !< Allocated on the device (FUNDAL) or the host.
   real(R_P), pointer, intent(inout) :: fptr(:,:) !< Its pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_r2

   subroutine free_r6(on_device, fptr)
   !< Free the registers.
   logical,            intent(in)    :: on_device           !< Allocated on the device (FUNDAL) or the host.
   real(R_P), pointer, intent(inout) :: fptr(:,:,:,:,:,:)   !< Their pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_r6

   subroutine free_i1(on_device, fptr)
   !< Free an integer vector.
   logical,               intent(in)    :: on_device !< Allocated on the device (FUNDAL) or the host.
   integer(I4P), pointer, intent(inout) :: fptr(:)   !< Its pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_i1

   subroutine free_i2(on_device, fptr)
   !< Free an integer matrix.
   logical,               intent(in)    :: on_device !< Allocated on the device (FUNDAL) or the host.
   integer(I4P), pointer, intent(inout) :: fptr(:,:) !< Its pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_i2

   subroutine free_i3(on_device, fptr)
   !< Free an integer array of rank 3.
   logical,               intent(in)    :: on_device   !< Allocated on the device (FUNDAL) or the host.
   integer(I4P), pointer, intent(inout) :: fptr(:,:,:) !< Its pointer.

   if (on_device) then
      call dev_free(fptr)
   else
      deallocate(fptr)
   endif
   nullify(fptr)
   endsubroutine free_i3

   subroutine assign_r1(on_device, dst, src)
   !< dst = src, dst allocated with src's bounds.
   logical,            intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(inout) :: dst(:)    !< Destination.
   real(R_P),          intent(in)    :: src(:)    !< Source.

   if (on_device) then
      call dev_assign_to_device(dst=dst, src=src)
   else
      if (associated(dst)) deallocate(dst)
      allocate(dst(lbound(src,1):ubound(src,1)), source=src)
   endif
   endsubroutine assign_r1

   subroutine assign_r2(on_device, dst, src)
   !< dst = src, dst allocated with src's bounds.
   logical,            intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(inout) :: dst(:,:)  !< Destination.
   real(R_P),          intent(in)    :: src(:,:)  !< Source.

   if (on_device) then
      call dev_assign_to_device(dst=dst, src=src)
   else
      if (associated(dst)) deallocate(dst)
      allocate(dst(lbound(src,1):ubound(src,1), lbound(src,2):ubound(src,2)), source=src)
   endif
   endsubroutine assign_r2

   subroutine assign_i1(on_device, dst, src)
   !< dst = src, dst allocated with src's bounds.
   logical,               intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   integer(I4P), pointer, intent(inout) :: dst(:)    !< Destination.
   integer(I4P),          intent(in)    :: src(:)    !< Source.

   if (on_device) then
      call dev_assign_to_device(dst=dst, src=src)
   else
      if (associated(dst)) deallocate(dst)
      allocate(dst(lbound(src,1):ubound(src,1)), source=src)
   endif
   endsubroutine assign_i1

   subroutine assign_i2(on_device, dst, src)
   !< dst = src, dst allocated with src's bounds.
   logical,               intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   integer(I4P), pointer, intent(inout) :: dst(:,:)  !< Destination.
   integer(I4P),          intent(in)    :: src(:,:)  !< Source.

   if (on_device) then
      call dev_assign_to_device(dst=dst, src=src)
   else
      if (associated(dst)) deallocate(dst)
      allocate(dst(lbound(src,1):ubound(src,1), lbound(src,2):ubound(src,2)), source=src)
   endif
   endsubroutine assign_i2

   subroutine assign_i3(on_device, dst, src)
   !< dst = src, dst allocated with src's bounds.
   logical,               intent(in)    :: on_device  !< Device memory (FUNDAL) or host memory.
   integer(I4P), pointer, intent(inout) :: dst(:,:,:) !< Destination.
   integer(I4P),          intent(in)    :: src(:,:,:) !< Source.

   if (on_device) then
      call dev_assign_to_device(dst=dst, src=src)
   else
      if (associated(dst)) deallocate(dst)
      allocate(dst(lbound(src,1):ubound(src,1), lbound(src,2):ubound(src,2), lbound(src,3):ubound(src,3)), source=src)
   endif
   endsubroutine assign_i3

   subroutine copy_r1(on_device, dst, src)
   !< dst = src, dst allocated.
   logical,            intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(inout) :: dst(:)    !< Destination.
   real(R_P),          intent(in)    :: src(:)    !< Source.

   if (on_device) then
      call dev_memcpy_to_device(dst=dst, src=src)
   else
      dst = src
   endif
   endsubroutine copy_r1

   subroutine copy_r2(on_device, dst, src)
   !< dst = src, dst allocated.
   logical,            intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   real(R_P), pointer, intent(inout) :: dst(:,:)  !< Destination.
   real(R_P),          intent(in)    :: src(:,:)  !< Source.

   if (on_device) then
      call dev_memcpy_to_device(dst=dst, src=src)
   else
      dst = src
   endif
   endsubroutine copy_r2

   subroutine copy_i1(on_device, dst, src)
   !< dst = src, dst allocated.
   logical,               intent(in)    :: on_device !< Device memory (FUNDAL) or host memory.
   integer(I4P), pointer, intent(inout) :: dst(:)    !< Destination.
   integer(I4P),          intent(in)    :: src(:)    !< Source.

   if (on_device) then
      call dev_memcpy_to_device(dst=dst, src=src)
   else
      dst = src
   endif
   endsubroutine copy_i1
endmodule selah_mem
