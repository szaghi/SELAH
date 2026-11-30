type(stepper)          :: st, sp                       ! the field's stepper and its companion, the particles'
type(box)              :: bx, bp
real(R_P), allocatable :: e(:,:,:,:,:)                  ! E at the right face of each cell: e(1,i,1,1,b)
real(R_P), allocatable :: p(:,:), pt(:,:)               ! p(8,NP): x 1:3, v 4:6, q 7, m 8; pt: a look-ahead
real(R_P), allocatable :: h(:,:,:,:,:), jk(:,:,:,:,:), jall(:,:,:,:,:,:) ! H, J_k and the stage currents
