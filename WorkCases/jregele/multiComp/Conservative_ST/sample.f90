       !! Central flux based Transport terms (Finite volume like)
       CALL c_diff_fast(v(:,1:dim+1), duF(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 4, 10, dim+1, 1, dim+1)
       CALL c_diff_fast(v(:,1:dim+1), duB(1:dim+1,:,1:dim), d2u(1:dim+1,:,1:dim), j_lev, ng, 2, 10, dim+1, 1, dim+1)

       !! intermediate variables "pay attention how you pass the variables to c_diff_fast"

       !!$ Backward-Forward Y-direction shifting and averaging
       Fd(:,1) = du(2,:,1)
       Fd(:,2) = du(3,:,1)
       !! FORWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
       du_FYshifted_Cdiff(:,1) = du(2,:,1) + d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
       du_FYshifted_Cdiff(:,2) = du(3,:,1) + d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
       !! BACKWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
       du_BYshifted_Cdiff(:,1) = du(2,:,1) - d2uFX(1,:,2)*h_arr(2,:)/2.0_pr
       du_BYshifted_Cdiff(:,2) = du(3,:,1) - d2uFX(2,:,2)*h_arr(2,:)/2.0_pr
       
       !!$ Backward-Forward X-direction shifting and averaging
       Fd(:,1) = du(2,:,2)
       Fd(:,2) = du(3,:,2)
       !! FORWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 4, 10, dim, 1, dim)
       du_FXshifted_Cdiff(:,1) = du(2,:,2) + d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
       du_FXshifted_Cdiff(:,2) = du(3,:,2) + d2uFX(2,:,1)*h_arr(1,:)/2.0_pr
       !! BACKWARD
       CALL c_diff_fast(Fd(:,1:dim), d2uFX(1:dim,:,1:dim), d2u(1:dim,:,1:dim), j_lev, ng, 2, 10, dim, 1, dim)
       du_BXshifted_Cdiff(:,1) = du(2,:,2) - d2uFX(1,:,1)*h_arr(1,:)/2.0_pr
       du_BXshifted_Cdiff(:,2) = du(3,:,2) - d2uFX(2,:,1)*h_arr(1,:)/2.0_pr

       !!$ Shift velocities for energy terms
       u_FXshifted(:,1) = v(:,2) + duF(2,:,1)*h_arr(1,:)/2.0_pr
       u_FXshifted(:,2) = v(:,3) + duF(3,:,1)*h_arr(1,:)/2.0_pr
       u_FYshifted(:,1) = v(:,2) + duF(2,:,2)*h_arr(2,:)/2.0_pr
       u_FYshifted(:,2) = v(:,3) + duF(3,:,2)*h_arr(2,:)/2.0_pr

       u_BXshifted(:,1) = v(:,2) - duB(2,:,1)*h_arr(1,:)/2.0_pr
       u_BXshifted(:,2) = v(:,3) - duB(3,:,1)*h_arr(1,:)/2.0_pr
       u_BYshifted(:,1) = v(:,2) - duB(2,:,2)*h_arr(2,:)/2.0_pr
       u_BYshifted(:,2) = v(:,3) - duB(3,:,2)*h_arr(2,:)/2.0_pr

       !! Shift and average alpha for transport terms ( physical viscosity)
       muT_FavX(:) = muT(:) + h_arr(1,:)*duF(1,:,1)/2.0_pr*(1.0_pr - mu21)
       muT_FavY(:) = muT(:) + h_arr(2,:)*duF(1,:,2)/2.0_pr*(1.0_pr - mu21)

       muT_BavX(:) = muT(:) - h_arr(1,:)*duB(1,:,1)/2.0_pr*(1.0_pr - mu21)
       muT_BavY(:) = muT(:) - h_arr(2,:)*duB(1,:,2)/2.0_pr*(1.0_pr - mu21)
