import { render, screen, waitFor } from "@testing-library/react";
import userEvent from "@testing-library/user-event";
import { afterEach, beforeEach, expect, it, vi } from "vitest";
import App from "../App";

vi.mock("../components/Plot", () => ({ default: ({ label }) => <div role="img" aria-label={label} /> }));

const model = {
  model_name: "Elastic-Net", trained_on: "83 donors", transform: "log2((count + 0.5) / (total_mapped_reads + 1) * 1e6)",
  threshold: 0.5, cv_performance: { ROC_AUC_mean: 0.719, Sensitivity_mean: 0.647, Specificity_mean: 0.63 },
  features: [{ feature_id: "chr1_1_2", host_gene: "GENEA" }, { feature_id: "chr2_3_4", host_gene: "GENEB" }],
  disclaimer: "x",
};
const contribution = { feature_id: "chr1_1_2", host_gene: "GENEA", read_count: 3, log2_value: -3.1, weight: 0.5, contribution: 0.42 };
const goodResult = {
  sample_id: "s1", valid: true, issues: [], unit: "bsj_read_count", cell_type: "TCPY", probability: 0.734, classification: "AD-class",
  total_mapped_reads: 50000000, n_detected: 1, top_contributions: [contribution], other_contribution: -0.1, intercept: 0.23,
};

let predictBody;
function mockFetch(result) {
  globalThis.fetch = vi.fn(async (url, opts) => {
    if (url.endsWith("/api/model")) return new Response(JSON.stringify(model));
    if (url.endsWith("/api/predict")) {
      predictBody = JSON.parse(opts.body);
      return new Response(JSON.stringify({ file_issues: [], results: [result] }));
    }
    return new Response("not found", { status: 404 });
  });
}

beforeEach(() => mockFetch(goodResult));
afterEach(() => vi.restoreAllMocks());

async function fillForm(user) {
  await screen.findByText("chr1_1_2");
  await user.selectOptions(screen.getByLabelText("Cell type"), "TCPY");
  await user.type(screen.getByPlaceholderText(/58016993/), "50000000");
  await user.type(screen.getByLabelText("Value for chr1_1_2"), "3");
  await user.type(screen.getByLabelText("Value for chr2_3_4"), "0");
}

it("shows the header, disclaimer and the model's circRNAs", async () => {
  render(<App />);
  expect(screen.getByRole("heading", { level: 1 })).toHaveTextContent("circRNA-AD Predictor");
  expect(screen.getByRole("note")).toHaveTextContent("not a clinically validated diagnosis or medical recommendation");
  expect(await screen.findByText("chr2_3_4")).toBeInTheDocument();
});

it("blocks prediction until every value is valid", async () => {
  const user = userEvent.setup();
  render(<App />);
  await screen.findByText("chr1_1_2");
  await user.click(screen.getByRole("button", { name: "Predict" }));
  expect(screen.getAllByText("Required")).toHaveLength(2);
  expect(globalThis.fetch).toHaveBeenCalledTimes(1); // only the model request
});

it("sends numeric values and shows probability, classification and contributions", async () => {
  const user = userEvent.setup();
  render(<App />);
  await fillForm(user);
  await user.click(screen.getByRole("button", { name: "Predict" }));
  expect(await screen.findByTestId("probability")).toHaveTextContent("0.734");
  expect(predictBody.samples[0]).toMatchObject({ cell_type: "TCPY", unit: "bsj_read_count", total_mapped_reads: 50000000, values: { chr1_1_2: 3, chr2_3_4: 0 } });
  expect(screen.getByText("AD-class")).toBeInTheDocument();
  expect(screen.getByText("+0.420")).toBeInTheDocument();
  expect(screen.getByRole("button", { name: "Download PDF report" })).toBeInTheDocument();
});

it("explains invalid input instead of showing a probability", async () => {
  mockFetch({ sample_id: "s1", valid: false, unit: "bsj_read_count", out_of_range: [],
    issues: [{ level: "error", message: "Only 1 of 139 model circRNAs are detected." }] });
  const user = userEvent.setup();
  render(<App />);
  await fillForm(user);
  await user.click(screen.getByRole("button", { name: "Predict" }));
  await waitFor(() => expect(screen.getByText(/Only 1 of 139/)).toBeInTheDocument());
  expect(screen.queryByTestId("probability")).not.toBeInTheDocument();
});
