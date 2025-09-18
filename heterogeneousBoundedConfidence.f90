program heterogeneousBoundedConfidence
    ! Heterogeneous Bounded Confidence Model: Simulates opinion evolution in a population
    ! Parameter explanations:
    ! num_agents: Total number of individuals; num_neighbors: Number of left/right neighbors per individual
    ! max_steps: Maximum number of simulation steps; ensemble_size: Number of ensemble experiments (for statistical averaging)
    parameter(num_agents=1000, num_neighbors=5, max_steps=5000000, ensemble_size=500)
    
    ! Variable declarations
    integer :: i, j, k, ens_idx, step, interact_pair  ! Loop control variables
    integer :: left_neighbor(num_agents, num_neighbors)  ! Stores left neighbor indices for each agent
    integer :: right_neighbor(num_agents, num_neighbors) ! Stores right neighbor indices for each agent
    real*8 :: opinion(num_agents, 2)  ! opinion(i,1): Current opinion; opinion(i,2): Temporary opinion
    real*8 :: local_order_i, local_order_j  ! Local order parameters for agents i and j
    real*8 :: conf_i, conf_j  ! Confidence thresholds for agents i and j
    real*8 :: alpha  ! Nonlinear parameter for confidence function
    real*8 :: total_change, change(num_agents)  ! Total opinion change and individual changes
    real*8 :: learning_rate, threshold_ep  ! Opinion update rate and confidence threshold parameter
    real*8 :: conv_threshold, temp_val, opinion_range  ! Convergence threshold, temporary variable, opinion range
    real*8 :: conv_count  ! Convergence counter (for ensemble averaging)
    real*8 :: rand_val  ! Random number variable
    integer :: conv_cont_counter  ! Continuous convergence counter
    character(len=100) :: filename  ! Output filename
    
    ! Initialize random number generator
    call random_seed()
    
    ! Open output file: Stores convergence probabilities for different parameters
    open(2, file="convergence_summary.dat", status="unknown")
    
    ! ==============================
    ! Generate circular topology and determine left/right neighbors for each agent
    ! ==============================
    do i = 1, num_agents
        do j = 1, num_neighbors
            if (i <= j) then  ! Left neighbor wraps around from right when exceeding left boundary
                left_neighbor(i,j) = i - j + num_agents
                right_neighbor(i,j) = i + j
            else if (i > j .and. i <= num_agents - j) then  ! Neighbors within normal range
                left_neighbor(i,j) = i - j
                right_neighbor(i,j) = i + j
            else if (i > num_agents - j) then  ! Right neighbor wraps around from left when exceeding right boundary
                left_neighbor(i,j) = i - j
                right_neighbor(i,j) = i + j - num_agents
            endif
        enddo
    enddo
    
    ! ==============================
    ! Initialize model parameters
    ! ==============================
    learning_rate = 0.50d0    ! Opinion update rate (learning rate)
    threshold_ep = 0.850d0    ! Threshold parameter for confidence function
    conv_threshold = 0.000010d0  ! Threshold for convergence judgment (critical value for total opinion change)
    
    ! Iterate over different alpha values (control nonlinearity of confidence function)
    do alpha = 10.900d0, 15.010d0, 0.30d0
        conv_count = 0.0d0  ! Reset convergence counter for current alpha
        
        ! Perform ensemble experiments (for statistical averaging)
        do ens_idx = 1, ensemble_size
            write(*,*) 'Current parameters: alpha=', alpha, ' neighbors=', num_neighbors, ' ep=', threshold_ep, ' ensemble index=', ens_idx
            
            conv_cont_counter = 0  ! Reset continuous convergence counter
            
            ! Generate filename for current ensemble snapshot
            write(filename, '(''alpha='',f6.2,''_mu='',f4.2,''_ep='',f4.2,''_ens='',i3,''_snapshot.dat'')') alpha, learning_rate, threshold_ep, ens_idx
            open(13, file=filename, status="unknown")
            
            ! Initialize opinions for all agents (randomly distributed in [0,1) interval)
            do i = 1, num_agents
                call random_number(rand_val)
                opinion(i,1) = rand_val  ! Initial opinion
            enddo
            
            ! ==============================
            ! Main simulation loop: Opinion evolution process
            ! ==============================
            do step = 2, max_steps  ! Simulation step loop
                do interact_pair = 1, num_agents/2  ! Select num_agents/2 random pairs for interaction each step
                    ! Randomly select an agent i and one of its neighbors j (from 2*num_neighbors neighbors)
                    call random_number(rand_val)
                    i = ceiling(real(num_agents) * rand_val)  ! Randomly select agent i
                    call random_number(rand_val)
                    k = ceiling(real(2*num_neighbors) * rand_val)  ! Randomly select neighbor direction and distance
                    
                    ! Determine index of neighbor j (left or right neighbor)
                    if (k <= num_neighbors) then
                        j = left_neighbor(i, k)  ! Left neighbor
                    else
                        j = right_neighbor(i, k - num_neighbors)  ! Right neighbor
                    endif
                    
                    ! ==============================
                    ! Calculate local order parameters (measure local opinion consistency)
                    ! ==============================
                    local_order_i = 0.0d0
                    local_order_j = 0.0d0
                    do k = 1, num_neighbors
                        ! Sum of opinion differences between agent i and its left/right neighbors
                        local_order_i = local_order_i + abs(opinion(i,1) - opinion(left_neighbor(i,k),1)) + abs(opinion(i,1) - opinion(right_neighbor(i,k),1))
                        ! Sum of opinion differences between agent j and its left/right neighbors
                        local_order_j = local_order_j + abs(opinion(j,1) - opinion(left_neighbor(j,k),1)) + abs(opinion(j,1) - opinion(right_neighbor(j,k),1))
                    enddo
                    ! Normalization: divide by total number of neighbors (2*num_neighbors)
                    local_order_i = local_order_i / (2*num_neighbors)
                    local_order_j = local_order_j / (2*num_neighbors)
                    
                    ! ==============================
                    ! Calculate heterogeneous confidence levels (based on local order parameters)
                    ! ==============================
                    if (local_order_i > threshold_ep) then
                        conf_i = (1.0d0 - threshold_ep - ((local_order_i - threshold_ep)**alpha) / ((1.0d0 - threshold_ep)**(alpha - 1.0d0))) * threshold_ep
                    else
                        conf_i = (1.0d0 - threshold_ep + ((threshold_ep - local_order_i)**alpha) / (threshold_ep**(alpha - 1.0d0))) * threshold_ep
                    endif
                    
                    if (local_order_j > threshold_ep) then
                        conf_j = (1.0d0 - threshold_ep - ((local_order_j - threshold_ep)**alpha) / ((1.0d0 - threshold_ep)**(alpha - 1.0d0))) * threshold_ep
                    else
                        conf_j = (1.0d0 - threshold_ep + ((threshold_ep - local_order_j)**alpha) / (threshold_ep**(alpha - 1.0d0))) * threshold_ep
                    endif
                    
                    ! ==============================
                    ! Deffuant-Weisbuch (DW) opinion update model
                    ! ==============================
                    ! If opinion difference is less than confidence level, influence each other and update opinions
                    if (abs(opinion(i,1) - opinion(j,1)) < conf_i) then
                        opinion(i,2) = opinion(i,1) + learning_rate * (opinion(j,1) - opinion(i,1))
                        change(i) = opinion(i,2) - opinion(i,1)  ! Record opinion change
                        opinion(i,1) = opinion(i,2)  ! Update current opinion
                    else
                        change(i) = 0.0d0  ! No opinion change
                    endif
                    
                    if (abs(opinion(i,1) - opinion(j,1)) < conf_j) then
                        opinion(j,2) = opinion(j,1) + learning_rate * (opinion(i,1) - opinion(j,1))
                        change(j) = opinion(j,2) - opinion(j,1)  ! Record opinion change
                        opinion(j,1) = opinion(j,2)  ! Update current opinion
                    else
                        change(j) = 0.0d0  ! No opinion change
                    endif
                enddo  ! End loop for individual interactions in current step
                
                ! ==============================
                ! Convergence check: Whether total opinion change is below threshold
                ! ==============================
                total_change = 0.0d0
                do i = 1, num_agents
                    total_change = total_change + abs(change(i))  ! Sum all individual opinion changes
                enddo
                
                ! Considered converged if total change remains below threshold for 1000 consecutive steps
                if (total_change < conv_threshold) then
                    conv_cont_counter = conv_cont_counter + 1
                else
                    conv_cont_counter = 0  ! Reset counter if convergence not maintained
                endif
                
                ! If converged, exit main loop
                if (conv_cont_counter >= 1000) then
                    write(*,*) 'Convergence reached at step: ', step
                    goto 100  ! Jump to result output
                endif
            enddo  ! End main simulation loop (step loop)
            
100         continue  ! Post-convergence processing
            ! Output final opinion distribution for current ensemble
            do i = 1, num_agents
                write(13, *) i, opinion(i,1)
            enddo
            close(13)  ! Close snapshot file
            
            ! ==============================
            ! Cluster analysis (judge opinion consistency through sorting)
            ! ==============================
            ! Bubble sort: Sort opinions in ascending order
            do i = 1, num_agents
                do j = 1, num_agents - i
                    if (opinion(j,1) > opinion(j+1,1)) then
                        temp_val = opinion(j,1)
                        opinion(j,1) = opinion(j+1,1)
                        opinion(j+1,1) = temp_val
                    endif
                enddo
            enddo
            
            ! Calculate opinion range (maximum - minimum)
            opinion_range = abs(opinion(num_agents,1) - opinion(1,1))
            write(*,*) 'Opinion range: ', opinion_range
            
            ! Considered fully converged (single cluster formed) if opinion range is sufficiently small
            if (opinion_range <= conv_threshold * 10) then
                conv_count = conv_count + 1.0d0  ! Increment convergence counter
                write(*,*) 'Current convergence count: ', conv_count
            endif
        enddo  ! End ensemble experiment loop
        
        ! Calculate convergence probability for current alpha (ensemble average)
        conv_count = conv_count / real(ensemble_size)
        write(2, *) alpha, threshold_ep, conv_count  ! Write to result file
    enddo  ! End alpha parameter loop
    
    ! Close output file
    close(2)
    
end program heterogeneousBoundedConfidence
