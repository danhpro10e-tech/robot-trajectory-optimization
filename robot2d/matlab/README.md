# Mô phỏng MATLAB và Simulink cho robot phẳng 2R

Các script dưới đây là chuỗi mô phỏng của phần nghiên cứu ban đầu. Với các phép thử mới về jerk liên tục và giới hạn mô-men thấp, xem [notebook kiểm chứng Python](../Robot_2R_Kiem_chung_Minimax_Jerk.ipynb) và [notebook giới hạn mô-men thấp](../Robot_2R_Toi_uu_Momen_Thap.ipynb).

## Chuỗi thực nghiệm MATLAB

Mở thư mục này trong MATLAB và chạy từng script. Với những bước mở hộp thoại chọn tệp, chọn đúng kết quả đầu vào dưới đây.

| Script | Dữ liệu cần chọn hoặc kết quả tạo ra |
| --- | --- |
| [Baseline ngôi sao](robot2dof_baseline.m) | Tạo `baseline_results_N2001/baseline_data.mat`. |
| [Bước 2 – Phân bổ lại thời gian](robot2dof_step2_retime.m) | Chọn `baseline_data.mat` của ngôi sao. Tạo `step2_data.mat`. |
| [Bước 3 – Kiểm chứng](robot2dof_step3_verify.m) | Chọn `step2_data.mat`. |
| [Bước 4 – So sánh fmincon](robot2dof_step4_fmincon.m) | Chọn `step2_data.mat`. Cần Optimization Toolbox. |
| [Bước 5 – Ràng buộc hoạt động](robot2dof_step5_active_bounds.m) | Chọn `baseline_data.mat` của ngôi sao. |
| [Baseline hình chữ nhật](robot2dof_baseline_rectangle.m) | Tạo `rectangle_baseline_results/baseline_data.mat`. |
| [Bước 6 – So sánh thời lượng](robot2dof_step6_compare_timing.m) | Chọn `baseline_data.mat` của hình chữ nhật. |
| [Bước 7 – Kiểm tra vị trí](robot2dof_step7_positions.m) | Chạy trực tiếp. |
| [Bước 8 – Mô phỏng bám quỹ đạo](robot2dof_step8_tracking.m) | Chạy trực tiếp. |

Các script `step1_cubic_spline.m` đến `step8_interval_bnb.m` thuộc nhánh thử nghiệm spline bậc ba. Các bước dùng `fmincon` cần Optimization Toolbox. [Script nhánh cận số học khoảng](step8_interval_bnb.m) cần thêm INTLAB.

## Mô hình Simulink

- [CanhTayRobot.slx](CanhTayRobot.slx)
- [Robot_2DOF_Control.slx](Robot_2DOF_Control.slx)
- [Robot_2DOF_Multibody.slx](Robot_2DOF_Multibody.slx)

Mô hình được lưu từ bộ dự án MATLAB R2026b. Mở các tệp `.slx` bằng MATLAB có Simulink. Mô hình Multibody cần Simscape Multibody. Trạng thái chạy của các mô hình chưa được kiểm tra lại khi nhập vào repository.
