# Tối ưu quỹ đạo robot vẽ

Dự án của **Phan Văn Danh** nghiên cứu cách phân bổ thời gian trên một đường vẽ cố định để giảm jerk khớp cực đại và thỏa giới hạn mô-men. Kết quả chính dùng robot phẳng 2R vẽ ngôi sao năm cánh. Thư mục 3R lưu phần mô phỏng đường đi trên khung lập phương và điều khiển bám quỹ đạo từ giai đoạn trước.

## Bài toán 2R

Đầu vào gồm năm đoạn thẳng nối các đỉnh ngôi sao, mô hình robot, tổng thời gian (T) và giới hạn vận tốc, gia tốc, mô-men. Biến quyết định là thời lượng (h_i) của mỗi đoạn. Nếu (C_i) là đỉnh jerk khớp của đoạn (i) khi chuẩn hóa thời lượng về một giây, hàm mục tiêu là:

```math
\min_{h_i > 0}\max_i \frac{C_i}{h_i^3},
\qquad \sum_i h_i = T.
```

Nội suy bậc 7 đưa vận tốc, gia tốc và jerk về 0 ở hai đầu mỗi đoạn. Số học khoảng cho cận dưới và cận trên của giá trị minimax trên toàn đoạn. Phép lấy mẫu dày đối chiếu kết quả và tạo đồ thị.

| Phép thử | Kết quả |
| --- | --- |
| 10 s, giới hạn mô-men 3,0 và 1,5 N·m | Đổi từ bậc 5 sang bậc 7 giảm jerk minimax khoảng 16,6% và triệt bước nhảy jerk tại nút nối. |
| 14,2 s, giới hạn 0,65 và 0,35 N·m | Chia đều vượt giới hạn khớp 1. Lịch minimax khả thi có khoảng chứa giá trị tối ưu [2,351344, 2,356527] rad/s³. |
| 16 s, giới hạn 0,65 và 0,35 N·m | Cả hai lịch khả thi. Minimax giảm jerk cực đại 4,82–4,88% so với chia đều. |

![So sánh jerk bậc 5 và bậc 7 tại các nút nối](robot2d/figures/Robot_2R_Jerk_tai_nut_noi.png)

[Đồ thị phân bổ thời gian ở 14,2 s](robot2d/figures/Robot_2R_Phan_bo_Momen_Thap.png) · [Đồ thị jerk theo tổng thời gian](report2r/expanded/jerk_theo_ngan_sach.png)

## Chạy lại kết quả

**Google Colab.** Tải notebook về, mở bằng *File → Upload notebook*, rồi chạy tất cả các ô theo thứ tự. Hai notebook 2R tự chứa mã chứng nhận. Bước số học khoảng có thể mất vài phút.

| Notebook | Nội dung |
| --- | --- |
| [Kiểm chứng minimax jerk 2R](robot2d/Robot_2R_Kiem_chung_Minimax_Jerk.ipynb) | So sánh bậc 5 và bậc 7 ở 10 s. |
| [Tối ưu 2R với giới hạn mô-men thấp](robot2d/Robot_2R_Toi_uu_Momen_Thap.ipynb) | Tìm ngưỡng khả thi và chứng nhận nghiệm tại 14,2 s. |
| [Tối ưu quỹ đạo 3R](robot3d/Robot_3R_Toi_uu_Colab.ipynb) | Phân bổ thời gian và mô phỏng bám đường trên khung lập phương. Kiểm tra tối ưu trên lưới. |

**Python 3.12.** Từ thư mục gốc của repository, chạy:

```bash
python -m pip install -r requirements.txt
python report2r/evidence/check_samples.py
python robot2d/low_torque.py
python report2r/expanded/experiment.py
```

Lệnh đầu tiên sau cài đặt kiểm tra lịch 14,2 s trên hai lưới 1.001 và 2.001 điểm mỗi đoạn. Lệnh thứ hai chạy lại chứng nhận khoảng ở 14,2 s. Lệnh cuối dùng các cận thời lượng đã lưu trong `robot2d/low_torque_result.json` để khảo sát tổng thời gian từ 13,91 đến 20 s. Hai script trong `report2r/` ghi kết quả kiểm tra vào các tệp `results.json` cùng thư mục.

## Báo cáo và mã nguồn

- [Báo cáo tiếng Việt](docs/Bao_cao_robot_PhanVanDanh_Bo_sung_Tai_lieu_tham_khao.docx). Mục 11 trình bày mô hình tối ưu, công thức kiểm chứng, số liệu và tài liệu tham khảo.
- [Mã Python cho 2R](robot2d) và [đối chiếu kết quả](report2r).
- [Chuỗi MATLAB và mô hình Simulink cho 2R](robot2d/matlab/README.md), kèm thứ tự chạy và các tệp đầu vào.
- [Mã MATLAB cho 3R](robot3d/matlab) và [dữ liệu so sánh bộ điều khiển](robot3d/Robot_3R_Step4_ket_qua_Python.csv).

Các kết quả 2R ở 14,2 và 16 s thuộc quỹ đạo tham chiếu trong mô phỏng với hai bộ tham số động lực học và biên nhiễu xác định. Các lịch này chưa được thử trên robot thật hoặc đánh giá sai số bám vòng kín.
