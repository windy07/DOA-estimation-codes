import numpy as np
import sys

def generate(metric_name_arr: np.ndarray, net_name_arr: np.ndarray, metric_mat: np.ndarray, file_loc: str, best_mode: str):
    nb_net = net_name_arr.shape[0]
    nb_metric = metric_name_arr.shape[0]
    with open(file_loc,'w') as fh:
        fh.write('\n')
        fh.write(r'\scriptsize'+'\n')
        fh.write(r'\begin{table}'+'\n')
        fh.write('   \centering'+'\n')
        fh.write(r'     \begin{tabular}{lc'+nb_net*'c'+'}'+'\n')
        fh.write(r'         \toprule'+'\n')

        cur_line = '         & '
        for i in range(nb_net):
            net_name = net_name_arr[i].replace('_',' ')
            if not i==(nb_net-1):
                cur_line += f' {net_name} &'
            else:
                cur_line += f' {net_name}'+r'\\'+'\n'
        fh.write(cur_line)
        fh.write('         \midrule'+'\n')

        for i in range(nb_metric):
            cur_line = f'         {metric_name_arr[i]} & '
            for j in range(nb_net):
                if best_mode == 'min':
                    best_line = np.min(metric_mat[i,:])
                elif best_mode == 'max':
                    best_line = np.max(metric_mat[i,:])
                else:
                    sys.exit('best_mode not implemented')   
                if metric_mat[i,j] == best_line:
                    text_metric = r' $\mathbf{'+f'{metric_mat[i,j]:.3f}'+r'}$'
                else:
                    text_metric = f' ${metric_mat[i,j]:.3f}$'
                if not j == (nb_net-1):
                    cur_line += f' {text_metric} &'
                else:
                    cur_line += f' {text_metric}'+r'\\'+'\n'
            fh.write(cur_line)
            if not i == (nb_metric-1):
                fh.write('         \midrule'+'\n')

        fh.write(r'         \bottomrule'+'\n')
        fh.write(r'     \end{tabular}'+'\n')
        fh.write(r' \end{table}'+'\n')

