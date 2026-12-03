# code-shakti
Code for High Energy Materials using First Principles of Quantum Mechanics, Classical Dynamics, MLPs &amp; AI

module geometry_optimizer
    implicit none
    integer, parameter :: dp = kind(1.0d0)

contains

    ! Calculate potential energy and Cartesian gradients
    subroutine calculate_energy(n, x, energy, grad)
        integer, intent(in) :: n
        real(dp), intent(in) :: x(3,n)
        real(dp), intent(out) :: energy
        real(dp), intent(out) :: grad(3,n)

        real(dp) :: rvec(3), r, sr6, sr12
        real(dp) :: dedr
        real(dp), parameter :: epsilon = 1.0_dp
        real(dp), parameter :: sigma = 1.0_dp
        integer :: i, j

        energy = 0.0_dp
        grad = 0.0_dp

        do i = 1, n-1
            do j = i+1, n

                rvec = x(:,i) - x(:,j)
                r = sqrt(sum(rvec**2))

                if (r < 1.0e-10_dp) cycle

                sr6 = (sigma/r)**6
                sr12 = sr6**2

                ! Lennard-Jones potential
                energy = energy + 4.0_dp*epsilon * &
                         (sr12 - sr6)

                ! Analytical energy derivative
                dedr = 24.0_dp*epsilon/r * &
                       (sr6 - 2.0_dp*sr12)

                grad(:,i) = grad(:,i) + &
                            dedr*rvec/r

                grad(:,j) = grad(:,j) - &
                            dedr*rvec/r

            end do
        end do

    end subroutine calculate_energy


    ! Steepest Descent geometry optimization
    subroutine optimize_geometry(n, x)

        integer, intent(in) :: n
        real(dp), intent(inout) :: x(3,n)

        real(dp) :: grad(3,n)
        real(dp) :: trial(3,n)
        real(dp) :: trial_grad(3,n)
        real(dp) :: energy, trial_energy
        real(dp) :: alpha, grad_norm, g2
        integer :: iter, max_iter
        logical :: accepted

        max_iter = 100000

        call calculate_energy(n, x, energy, grad)

        print *, "Initial Energy:", energy

        do iter = 1, max_iter

            grad_norm = maxval(sqrt(sum(grad**2,dim=1)))

            ! Convergence criterion
            if (grad_norm < 1.0e-6_dp) exit

            g2 = sum(grad**2)
            alpha = 0.01_dp
            accepted = .false.

            ! Backtracking line search
            do while (alpha > 1.0e-12_dp)

                trial = x - alpha*grad

                call calculate_energy(n, trial, &
                                      trial_energy, trial_grad)

                if (trial_energy <= energy - &
                    1.0e-4_dp*alpha*g2) then

                    accepted = .true.
                    exit

                end if

                alpha = alpha*0.5_dp

            end do

            if (.not. accepted) exit

            x = trial
            energy = trial_energy
            grad = trial_grad

            if (mod(iter,100) == 0) then
                print *, "Iteration:", iter, &
                         " Energy:", energy, &
                         " Gradient:", grad_norm
            end if

        end do

        print *, "Optimization iterations:", iter-1
        print *, "Final Energy:", energy
        print *, "Final Gradient:", &
                 maxval(sqrt(sum(grad**2,dim=1)))

    end subroutine optimize_geometry

end module geometry_optimizer


program molecular_geometry

    use geometry_optimizer
    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: natoms = 3

    real(dp) :: coordinates(3,natoms)
    integer :: i

    ! Initial Cartesian coordinates
    coordinates(:,1) = [0.0_dp, 0.0_dp, 0.0_dp]
    coordinates(:,2) = [1.5_dp, 0.0_dp, 0.0_dp]
    coordinates(:,3) = [0.75_dp, 1.4_dp, 0.0_dp]

    print *, "Starting Geometry Optimization"

    call optimize_geometry(natoms, coordinates)

    print *, "Optimized Coordinates (Angstrom)"

    do i = 1, natoms
        print *, i, coordinates(:,i)
    end do

end program molecular_geometry
