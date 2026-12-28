"""Fit the two-token masked denoiser on CPU and compare two sampling rules.

Run: python two_tokens.py (requires PyTorch). No downloads or GPU needed.
Rows: cat, dog. Columns: meow, woof. Each position uses local values 0, 1.
"""
import torch
from torch import nn
from torch.nn import functional as F

MASK = 2


def train(table):
    # Enumerate the four clean phrases and each nonempty mask pattern.
    x = torch.cartesian_prod(torch.arange(2), torch.arange(2))
    patterns = torch.tensor([[True, False], [False, True], [True, True]])
    x0 = x.repeat_interleave(3, dim=0)
    hidden = patterns.repeat(4, 1)
    xt = x0.masked_fill(hidden, MASK)
    # Under uniform r and the 1/r loss, each pattern integrates to 1/2:
    # integral_0^1 (1-r) dr = integral_0^1 r dr = 1/2.
    # The other factor 1/2 normalizes by the two original tokens.
    weights = table.flatten().repeat_interleave(3)/4
    model = nn.Sequential(nn.Linear(6, 12), nn.Tanh(), nn.Linear(12, 4)).double()

    def logits(tokens):
        features = F.one_hot(tokens, num_classes=3).double().flatten(1)
        return model(features).reshape(-1, 2, 2)

    optimizer = torch.optim.LBFGS(model.parameters(), max_iter=150,
                                  tolerance_grad=1e-11, tolerance_change=1e-14,
                                  line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad()
        ce = F.cross_entropy(logits(xt).transpose(1, 2), x0, reduction="none")
        loss = (weights * (hidden*ce).sum(dim=1)).sum()
        loss.backward()
        return loss

    optimizer.step(closure)
    return logits


@torch.no_grad()
def compare(logits):
    # Evaluate output probabilities exactly, avoiding finite sampling noise.
    inputs = torch.tensor([[MASK,MASK], [0,MASK], [1,MASK], [MASK,0], [MASK,1]])
    prob = logits(inputs).softmax(-1)
    first, second = prob[0]
    parallel = torch.outer(first, second)
    first_then_second = first[:, None] * prob[1:3,1]
    second_then_first = (second[:, None] * prob[3:5,0]).T
    return prob[1,1,0].item(), (first_then_second + second_then_first)/2, parallel


if __name__ == "__main__":
    torch.set_num_threads(1)
    torch.manual_seed(7)
    target = torch.tensor([[34, 16], [16, 34]], dtype=torch.float64)/100
    denoise = train(target)
    cond, serial, parallel = compare(denoise)
    print(f"P(meow | cat, MASK) = {cond:.6f}")
    for name, table in [("sequential", serial), ("parallel", parallel)]:
        tv = (table-target).abs().sum()/2
        print(f"{name}, TV = {tv.item():.6f}\n{table.tolist()}")
    torch.testing.assert_close(serial, target, rtol=0, atol=1e-5)
    torch.testing.assert_close(parallel, torch.full_like(target,.25), rtol=0, atol=1e-5)
