import numpy as np
import numpy.typing as npt


T = np.uint8
def multi_align(A: npt.NDArray[T], B: npt.NDArray[T], /,
                *, gap: float=4.0, mm: float=1.0) -> npt.NDArray[T]:
    assert (A.shape[:-1] == B.shape[:-1])
    assert (len(A.shape) >= 1)

    dp = np.zeros(A.shape[:-1] + (A.shape[-1] + 1, B.shape[-1] + 1))
    n, m = A.shape[-1]+1, B.shape[-1]+1
    for i in range(1, n):
        dp[..., i, 0] = dp[..., i-1, 0] + gap
    for j in range(1, m):
        dp[..., 0, j] = dp[..., 0, j-1] + gap
    for i in range(1, n):
        for j in range(1, m):
            dp[..., i, j] = np.minimum(dp[..., i-1, j-1] + mm * (A[..., i-1] != B[..., j-1]),
                                np.minimum(dp[..., i-1, j] + gap, dp[..., i, j-1] + gap))
    return dp[..., n-1, m-1]


def transfrom_list(string_list: list[str]) -> npt.NDArray[T]:
    assert (len(set([len(i) for i in string_list])) == 1)
    return np.frombuffer(
        ''.join(string_list).encode('ascii'),
        dtype=T
    ).reshape(len(string_list), len(string_list[0]))


if __name__ == "__main__":
    A = ['AGTC', 'ATGC', 'ATTC']
    B = ['ATC', 'AGG', 'ATC']
    print(multi_align(transfrom_list(A), transfrom_list(B)))
