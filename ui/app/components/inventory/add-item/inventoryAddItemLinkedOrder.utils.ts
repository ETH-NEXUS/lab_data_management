type LinkedSourceOrderParams = {
  // Order the form was last prefilled from, e.g. `130`. `null` = no prefill was done.
  appliedSourceOrderId: number | null
  // Material of that order at the moment of the prefill, e.g. `12`.
  appliedSourceMaterialId: number | null
  // Material currently chosen in the form, e.g. `12`. `0` = none chosen.
  selectedMaterialId: number
}

/**
 * Decides which order the saved stock item will be linked to.
 *
 * The item is linked only while the form still holds the material of the order
 * it was prefilled from. The window shows this result and the save sends it,
 * so both always agree.
 *
 * Accepted data examples:
 * - `{ appliedSourceOrderId: 130, appliedSourceMaterialId: 12, selectedMaterialId: 12 }`
 * - `{ appliedSourceOrderId: 130, appliedSourceMaterialId: 12, selectedMaterialId: 0 }`
 *
 * Returned examples:
 * - `130`
 * - `null`
 */
export const getLinkedSourceOrderId = ({
  appliedSourceOrderId,
  appliedSourceMaterialId,
  selectedMaterialId,
}: LinkedSourceOrderParams): number | null => {
  if (appliedSourceOrderId === null || appliedSourceMaterialId === null) {
    return null
  }

  if (appliedSourceMaterialId !== selectedMaterialId) {
    return null
  }

  return appliedSourceOrderId
}
